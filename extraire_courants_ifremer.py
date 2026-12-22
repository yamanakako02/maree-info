# -*- coding: utf-8 -*-
"""
extraire_courants_ifremer.py   (version 2 : fichier a deux niveaux)

Lit la prevision de courant des modeles Ifremer MARS2D (Finistere + Bretagne Sud, 250 m),
garde les 48 prochaines heures et ecrit un fichier compact pour le bateau.

Zone : Penmarc'h - Piriac.
Deux niveaux de finesse dans le meme fichier :
    - a moins de 10 milles de la cote (ou d'une ile) : cases de ~260 m (la grille fine)
    - ailleurs : cases de ~780 m (la grille grossiere)
Dans la bande ou les deux modeles Ifremer se recouvrent, on les melange en donnant moins de poids a un
modele pres de son bord ouvert (la ou il est peu fiable) : poids nul sur 5 km, plein a 15 km du bord.

Resultats (a cote du script) :
    courants_prevision.bin      fichier pour le bateau (format CMAF2)
    courants_prevision.bin.gz   le meme, compresse (ce qui sera telecharge)
    courants_prevision.json     petite fiche : date de calcul, validite, taille
    marees.json                 pleines et basses mers de 9 ports, en clair, au-dessus du zero des cartes

Utilisation :   python extraire_courants_ifremer.py
Besoin :        pip install netCDF4 numpy
"""
import os
import sys
import gzip
import hashlib
import json
import math
import time
import struct
import datetime as dt

import numpy as np
import netCDF4

DOSSIER = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------ reglages
ZONES = [  # (nom, adresse du modele)
    ("FINIS250", "https://tds1.ifremer.fr/thredds/dodsC/MARC-FINIS250-L1_MARS2D-FOR_FULL_TIME_SERIE"),
    ("SUDBZH250", "https://tds1.ifremer.fr/thredds/dodsC/MARC-SUDBZH250-L1_MARS2D-FOR_FULL_TIME_SERIE"),
]
LOCAL = os.environ.get("IFREMER_LOCAL")  # dossier de fichiers d'essai (tests hors ligne)

# Zone couverte : de Penmarc'h a Piriac
LAT_MIN = 47.10
LON_MIN = -4.70
DLAT = 0.007           # case grossiere : environ 780 m
DLON = 0.0105
NY = 129               # -> latitudes jusqu'a 48.003
NX = 239               # -> longitudes jusqu'a -2.191
SUB = 3                # chaque case grossiere = 3 x 3 cases fines (~260 m)
DLAT_F = DLAT / SUB
DLON_F = DLON / SUB
NYF, NXF = NY * SUB, NX * SUB
MILLES_FINES = 10.0    # bande fine : distance a la terre (milles)
# Melange des deux modeles pres de leurs bords ouverts
BORD_POIDS_NUL_KM = 5.0
BORD_POIDS_PLEIN_KM = 15.0
POIDS_MIN = 0.02

# Duree et pas de temps
HEURES_AVANT = 1       # on garde 1 h de passe
HEURES_APRES = 48      # 48 h dans le futur (la prevision s'arrete d'elle-meme a sa fin)
HEURES_MAREES = 96     # pleines et basses mers : plus loin que les courants
PAS_MIN = 30           # pas de temps du fichier (multiple de 15)
UNITE = 0.05           # m/s par unite entiere (precision 0,1 nd)
TERRE = -128
PROF_MIN = 4.0         # profondeur minimale (m) du point choisi pour la hauteur d'eau
AUCUNE = 0xFFFFFFFF    # case sans donnee dans la table d'adresses

# Niveau moyen au-dessus du zero des cartes (m), annuaire des marees (valeurs relevees sur maree.info)
PORTS = [  # (nom, latitude, longitude, niveau moyen)
    ("Camaret", 48.280, -4.595, 3.83), ("Brest", 48.383, -4.495, 4.13),
    ("Audierne", 48.015, -4.540, 3.07), ("Concarneau", 47.868, -3.915, 2.96),
    ("Glenan", 47.721, -3.953, 3.00), ("Lorient", 47.715, -3.352, 3.08),
    ("La Trinite", 47.585, -3.030, 3.30), ("Le Palais", 47.348, -3.152, 3.07),
    ("Le Croisic", 47.293, -2.512, 3.30),
]

KM_LAT = 111.2 * DLAT
KM_LON = 111.2 * math.cos(math.radians(LAT_MIN + NY * DLAT / 2)) * DLON
MARGE_C = int(math.ceil(MILLES_FINES * 1.852 / min(KM_LAT, KM_LON))) + 2   # marge (cases) pour voir la terre voisine
NYE, NXE = NY + 2 * MARGE_C, NX + 2 * MARGE_C
LAT_E0, LON_E0 = LAT_MIN - MARGE_C * DLAT, LON_MIN - MARGE_C * DLON
REF = dt.datetime(1900, 1, 1, tzinfo=dt.timezone.utc)
UNIX0 = dt.datetime(1970, 1, 1, tzinfo=dt.timezone.utc)


def reessayer(fonction, *args, essais=4, pause=45, quoi="lecture"):
    """Le serveur Ifremer est parfois lent : on reessaie quelques fois avant d'abandonner."""
    for n in range(1, essais + 1):
        try:
            return fonction(*args)
        except (OSError, RuntimeError) as e:
            if n == essais:
                raise
            print("  %s impossible (essai %d/%d) : %s -> nouvel essai dans %d s" % (quoi, n, essais, str(e)[:80], pause * n))
            time.sleep(pause * n)


def _ouvrir(nom, url):
    if LOCAL:
        return netCDF4.Dataset(os.path.join(LOCAL, nom + ".nc"))
    return netCDF4.Dataset(url)


def ouvrir(nom, url):
    return reessayer(_ouvrir, nom, url, quoi="ouverture de " + nom)


def vers_centre(a, axe):
    """U et V sont decales d'une demi-maille : on les ramene au centre."""
    a = np.ma.filled(a, np.nan).astype(float)
    b = np.roll(a, 1, axis=axe)
    return np.where(np.isnan(a), b, np.where(np.isnan(b), a, 0.5 * (a + b)))


def boite(lat, lon, la0, la1, lo0, lo1):
    dedans = (lat >= la0) & (lat <= la1) & (lon >= lo0) & (lon <= lo1)
    jj, ii = np.where(dedans)
    if jj.size == 0:
        return None
    return (max(jj.min() - 1, 0), jj.max() + 2, max(ii.min() - 1, 0), ii.max() + 2)


class Zone:
    def __init__(self, nom, url):
        t0 = time.time()
        self.nom = nom
        self.ds = ouvrir(nom, url)
        n_t = len(self.ds.variables["time"])
        self.off = max(0, n_t - 20000)          # on ne lit que la fin (~200 jours)
        self.temps = np.array(self.ds.variables["time"][self.off:])
        self.lat_full = np.array(self.ds.variables["latitude"][:])
        self.lon_full = np.array(self.ds.variables["longitude"][:])
        lat, lon = self.lat_full, self.lon_full
        la1, lo1 = LAT_MIN + NY * DLAT, LON_MIN + NX * DLON
        self.bz = boite(lat, lon, LAT_MIN - 0.02, la1 + 0.02, LON_MIN - 0.03, lo1 + 0.03)
        self.be = boite(lat, lon, LAT_E0, LAT_E0 + NYE * DLAT, LON_E0, LON_E0 + NXE * DLON)
        self.actif = self.bz is not None
        if not self.actif:
            print("  %s : ne touche pas la zone, ignore" % nom)
            return
        j0, j1, i0, i1 = self.bz
        self.lat, self.lon = lat[j0:j1, i0:i1], lon[j0:j1, i0:i1]
        # case grossiere et case fine de chaque point du modele
        iy = np.floor((self.lat - LAT_MIN) / DLAT).astype(int)
        ix = np.floor((self.lon - LON_MIN) / DLON).astype(int)
        ok = (iy >= 0) & (iy < NY) & (ix >= 0) & (ix < NX)
        self.cc = np.where(ok, iy * NX + ix, -1)
        iyf = np.floor((self.lat - LAT_MIN) / DLAT_F).astype(int)
        ixf = np.floor((self.lon - LON_MIN) / DLON_F).astype(int)
        okf = (iyf >= 0) & (iyf < NYF) & (ixf >= 0) & (ixf < NXF)
        self.cf = np.where(okf, iyf * NXF + ixf, -1)
        # profondeur (pour eviter les zones qui assechent aux ports)
        self.prof = np.ma.filled(self.ds.variables["H0"][:, :], np.nan).astype(float) \
            if "H0" in self.ds.variables else None
        print("  %s : %d x %d points utilises (ouvert en %.0f s)" % (
            nom, j1 - j0, i1 - i0, time.time() - t0))

    # ---- masque terre/mer sur la grille etendue (marge pour voir la terre autour de la zone)
    def masque_etendu(self, ks):
        """Retourne (domaine, mer) : cases grossieres etendues contenant un point du modele / une eau valide."""
        if self.be is None:
            return np.zeros(NYE * NXE, bool), np.zeros(NYE * NXE, bool)
        j0, j1, i0, i1 = self.be
        la, lo = self.lat_full[j0:j1, i0:i1], self.lon_full[j0:j1, i0:i1]
        iy = np.floor((la - LAT_E0) / DLAT).astype(int)
        ix = np.floor((lo - LON_E0) / DLON).astype(int)
        ok = (iy >= 0) & (iy < NYE) & (ix >= 0) & (ix < NXE)
        idx = np.where(ok, iy * NXE + ix, -1)
        domaine = np.bincount(idx[idx >= 0], minlength=NYE * NXE) > 0
        mer = np.zeros(NYE * NXE, bool)
        for k in ks:
            u = vers_centre(self.ds.variables["U"][k, j0:j1, i0:i1], 1)
            bon = np.isfinite(u) & (idx >= 0)
            mer |= np.bincount(idx[bon], minlength=NYE * NXE) > 0
        return domaine, mer

    def points_bord(self, k):
        """Mailles de mer sur le pourtour du modele (bord ouvert) proches de la zone : (lat, lon)."""
        u = vers_centre(self.ds.variables["U"][k, :, :], 1)
        mer = np.isfinite(u)
        anneau = np.zeros_like(mer)
        anneau[:3, :] = anneau[-3:, :] = anneau[:, :3] = anneau[:, -3:] = True
        b = mer & anneau
        la, lo = self.lat_full[b], self.lon_full[b]
        proche = (la > LAT_MIN - 0.4) & (la < LAT_MIN + NY * DLAT + 0.4) & \
                 (lo > LON_MIN - 0.5) & (lo < LON_MIN + NX * DLON + 0.5)
        return la[proche], lo[proche]

    def lire_bloc(self, ka, kb, stride):
        """Plusieurs instants d'un coup (une seule requete par variable)."""
        j0, j1, i0, i1 = self.bz
        s = (slice(ka, kb + 1, stride), slice(j0, j1), slice(i0, i1))
        u = vers_centre(reessayer(lambda: self.ds.variables["U"][s], quoi="lecture U"), 2)
        v = vers_centre(reessayer(lambda: self.ds.variables["V"][s], quoi="lecture V"), 1)
        return u, v

    def serie_niveau(self, lat, lon, k0, k1, prof_min=4.0):
        """Hauteur d'eau (m) au point de mer le plus proche, du pas k0 a k1."""
        d = (self.lat_full - lat) ** 2 + ((self.lon_full - lon) * 0.67) ** 2
        if np.nanmin(d) > 0.05 ** 2:
            return None
        if self.prof is not None:      # on evite les fonds < 4 m (estrans qui assechent)
            d = np.where(self.prof >= prof_min, d, np.inf)
        ordre = np.argsort(d, axis=None)[:25]
        for o in ordre:
            if not np.isfinite(d.flat[o]) or d.flat[o] > 0.06 ** 2:
                break
            j, i = np.unravel_index(o, d.shape)
            ser = reessayer(lambda: self.ds.variables["XE"][k0:k1 + 1, j, i], quoi="lecture du niveau")
            ser = np.ma.filled(ser, np.nan).astype(float)
            if np.isfinite(ser).all() and (ser.max() - ser.min()) > 1.5:
                return ser
        return None


def choisir_pas(zones, maintenant):
    z0 = zones[0]
    t = z0.temps
    debut = (maintenant - dt.timedelta(hours=HEURES_AVANT) - REF).total_seconds()
    fin = (maintenant + dt.timedelta(hours=HEURES_APRES) - REF).total_seconds()
    finm = (maintenant + dt.timedelta(hours=HEURES_MAREES) - REF).total_seconds()
    k0 = int(np.searchsorted(t, debut))
    k1 = int(min(np.searchsorted(t, fin, side="right") - 1, len(t) - 1))
    k1m = int(min(np.searchsorted(t, finm, side="right") - 1, len(t) - 1))
    for z in zones[1:]:
        if z.off != z0.off or len(z.temps) != len(t) or abs(z.temps[k0] - t[k0]) > 1 or abs(z.temps[k1] - t[k1]) > 1:
            print("Les deux modeles n'ont pas le meme axe de temps : arret.")
            sys.exit(1)
    if k1 <= k0:
        print("Pas de prevision disponible apres l'instant demande.")
        sys.exit(1)
    stride = max(1, PAS_MIN // 15)
    return k0 + z0.off, k1 + z0.off, k1m + z0.off, stride


def distance_km(plat, plon, blat, blon):
    """Distance (km) de chaque point (plat, plon : tableaux 1D) au plus proche point (blat, blon)."""
    if len(blat) == 0:
        return np.full(len(plat), np.inf)
    out = np.empty(len(plat))
    cs = np.cos(np.radians(plat))
    for a in range(0, len(plat), 1500):
        sl = slice(a, a + 1500)
        d = np.hypot((blat[None, :] - plat[sl, None]) * 111.2,
                     (blon[None, :] - plon[sl, None]) * 111.2 * cs[sl, None])
        out[sl] = d.min(axis=1)
    return out


def proche_de_la_terre(terre):
    """terre : tableau (NYE, NXE) booleen. Renvoie les cases a moins de MILLES_FINES milles d'une case de terre."""
    R = MILLES_FINES * 1.852
    rj, ri = int(math.ceil(R / KM_LAT)), int(math.ceil(R / KM_LON))
    proche = np.zeros_like(terre)
    for dj in range(-rj, rj + 1):
        for di in range(-ri, ri + 1):
            if (dj * KM_LAT) ** 2 + (di * KM_LON) ** 2 > R * R:
                continue
            ys, yd = (slice(max(dj, 0), NYE + min(dj, 0)), slice(max(-dj, 0), NYE + min(-dj, 0)))
            xs, xd = (slice(max(di, 0), NXE + min(di, 0)), slice(max(-di, 0), NXE + min(-di, 0)))
            proche[yd, xd] |= terre[ys, xs]
    return proche


def combler_trous(a, trou):
    """a : (2, NYF, NXF) avec NaN. Les cases 'trou' (sans point de modele) prennent la moyenne de leurs voisines
    si au moins 5 des 8 voisines sont de l'eau."""
    p = np.pad(a, ((0, 0), (1, 1), (1, 1)), constant_values=np.nan)
    s = np.zeros((2, NYF, NXF))
    c = np.zeros((NYF, NXF))
    for dj in (-1, 0, 1):
        for di in (-1, 0, 1):
            if dj == 0 and di == 0:
                continue
            v = p[:, 1 + dj:1 + dj + NYF, 1 + di:1 + di + NXF]
            ok = np.isfinite(v[0]) & np.isfinite(v[1])
            s += np.where(ok, v, 0.0)
            c += ok
    rempli = trou & ~np.isfinite(a[0]) & (c >= 5)
    out = a.copy()
    out[:, rempli] = s[:, rempli] / c[rempli]
    return out


def remplir_temps(arr):
    """arr : (..., nt, 2) int8. Un instant manquant (TERRE) dans une case qui a de l'eau a d'autres instants prend
    la valeur valide la plus proche dans le temps."""
    nt = arr.shape[-2]
    valide = arr[..., 0] != TERRE
    if valide.all() or not valide.any():
        return arr
    t = np.arange(nt)
    avant = np.maximum.accumulate(np.where(valide, t, -1), axis=-1)
    apres = np.minimum.accumulate(np.where(valide, t, nt + 10)[..., ::-1], axis=-1)[..., ::-1]
    choix = np.where(avant >= 0, avant, apres)
    ok = (choix >= 0) & (choix < nt)
    choix = np.clip(choix, 0, nt - 1)
    pris = np.take_along_axis(arr, choix[..., None].repeat(2, axis=-1), axis=-2)
    return np.where(ok[..., None], pris, arr)


def quantifier(x):
    """x : (2, ...) en m/s avec NaN -> int8 (TERRE si NaN)."""
    q = np.clip(np.rint(x / UNITE), -127, 127)
    return np.where(np.isfinite(x[0]) & np.isfinite(x[1]), q, TERRE).astype(np.int8)


def extremes(ser, epoch0, z0):
    """Pleines et basses mers d'une serie de hauteur (m, pas 15 min) : liste de (type, epoch, hauteur au-dessus du zero)."""
    n = len(ser)
    fen = 12      # +- 3 h
    sortie = []
    for i in range(1, n - 1):
        lo, hi = max(0, i - fen), min(n, i + fen + 1)
        for typ, ok in (("PM", ser[i] > ser[i - 1] and ser[i] >= ser[i + 1] and ser[i] == ser[lo:hi].max()),
                        ("BM", ser[i] < ser[i - 1] and ser[i] <= ser[i + 1] and ser[i] == ser[lo:hi].min())):
            if not ok:
                continue
            y0, y1, y2 = ser[i - 1], ser[i], ser[i + 1]
            den = y0 - 2 * y1 + y2
            off = 0.5 * (y0 - y2) / den if den != 0 else 0.0
            off = max(-1.0, min(1.0, off))
            h = y1 - 0.25 * (y0 - y2) * off
            sortie.append((typ, epoch0 + (i + off) * 900.0, float(h) + z0))
    # un sommet plat peut etre vu deux fois : on garde un seul extreme de meme type a moins de 4 h
    propre = []
    for e in sortie:
        if propre and propre[-1][0] == e[0] and e[1] - propre[-1][1] < 4 * 3600:
            continue
        propre.append(e)
    return propre


def heure_france(d_utc):
    """Heure legale francaise (UTC+1 / UTC+2) d'un datetime UTC naif."""
    def dernier_dimanche(mois):
        x = dt.datetime(d_utc.year, mois, 31, 1)
        while x.weekday() != 6:
            x -= dt.timedelta(days=1)
        return x
    ete = dernier_dimanche(3) <= d_utc < dernier_dimanche(10)
    return d_utc + dt.timedelta(hours=2 if ete else 1)


def calculer():
    maintenant = dt.datetime.now(dt.timezone.utc)
    print("Ouverture des modeles Ifremer ...")
    zones = [Zone(n, u) for n, u in ZONES]
    zact = [z for z in zones if z.actif]
    k0, k1, k1m, stride = choisir_pas(zones, maintenant)
    ks = list(range(k0, k1 + 1, stride))
    nt = len(ks)
    off = zones[0].off
    t_debut = REF + dt.timedelta(seconds=float(zones[0].temps[k0 - off]))
    t_fin = REF + dt.timedelta(seconds=float(zones[0].temps[ks[-1] - off]))
    print("Prevision gardee : du %s au %s UTC, %d instants" % (
        t_debut.strftime("%d/%m %H:%M"), t_fin.strftime("%d/%m %H:%M"), nt))

    # ---- 1. terre / mer et bande fine
    print("Carte terre/mer et bande fine ...")
    t1 = time.time()
    ks_masque = ks[::3][:8]
    domaine = np.zeros(NYE * NXE, bool)
    mer = np.zeros(NYE * NXE, bool)
    for z in zact:
        d_, m_ = z.masque_etendu(ks_masque)
        domaine |= d_
        mer |= m_
    terre = (domaine & ~mer).reshape(NYE, NXE)
    proche = proche_de_la_terre(terre)
    zs = (slice(MARGE_C, MARGE_C + NY), slice(MARGE_C, MARGE_C + NX))
    mer_z = mer.reshape(NYE, NXE)[zs]
    fine = mer_z & proche[zs]
    gros = mer_z & ~fine
    n_fine, n_gros = int(fine.sum()), int(gros.sum())
    print("  %d cases grossieres de mer : %d en maille fine (%.0f %%), %d en maille grossiere (%.0f s)" % (
        mer_z.sum(), n_fine, 100.0 * n_fine / max(1, mer_z.sum()), n_gros, time.time() - t1))

    # ---- 2. poids de chaque modele (distance a son bord ouvert)
    latc = LAT_MIN + (np.arange(NY) + 0.5) * DLAT
    lonc = LON_MIN + (np.arange(NX) + 0.5) * DLON
    LAc, LOc = np.meshgrid(latc, lonc, indexing="ij")
    for z in zact:
        blat, blon = z.points_bord(k0)
        dist = distance_km(LAc.ravel(), LOc.ravel(), blat, blon)
        g = np.clip((dist - BORD_POIDS_NUL_KM) / (BORD_POIDS_PLEIN_KM - BORD_POIDS_NUL_KM), POIDS_MIN, 1.0)
        z.g = np.where(z.cc >= 0, g[np.clip(z.cc, 0, None)], 0.0)
        print("  %s : %d mailles de bord ouvert proches de la zone" % (z.nom, len(blat)))

    # ---- 3. cases fines sans aucun point de modele (a combler par les voisines)
    cnt_f = np.zeros(NYF * NXF)
    for z in zact:
        cnt_f += np.bincount(z.cf[z.cf >= 0], minlength=NYF * NXF)
    trou = (cnt_f == 0).reshape(NYF, NXF)

    # ---- 4. lecture des courants et assemblage
    jf, if_ = np.where(fine)
    jc, ic = np.where(gros)
    tuiles = np.full((n_fine, SUB * SUB, nt, 2), TERRE, dtype=np.int8)
    simples = np.full((n_gros, nt, 2), TERRE, dtype=np.int8)
    n_c, n_f = NY * NX, NYF * NXF
    controle, controle_xy, controle_pos = [], [0.0, 0.0], None
    t0 = time.time()
    B = 12
    blocs = {}
    for it, k in enumerate(ks):
        if it % B == 0:
            ib = min(it + B, nt)
            blocs = {z.nom: z.lire_bloc(ks[it], ks[ib - 1], stride) for z in zact}
        m = it % B
        numc, denc = np.zeros((2, n_c)), np.zeros(n_c)
        numf, denf = np.zeros((2, n_f)), np.zeros(n_f)
        for z in zact:
            u, v = blocs[z.nom][0][m], blocs[z.nom][1][m]
            bon = np.isfinite(u) & np.isfinite(v)
            s = bon & (z.cc >= 0)
            idx, w = z.cc[s], z.g[s]
            denc += np.bincount(idx, weights=w, minlength=n_c)
            numc[0] += np.bincount(idx, weights=w * u[s], minlength=n_c)
            numc[1] += np.bincount(idx, weights=w * v[s], minlength=n_c)
            s = bon & (z.cf >= 0)
            idx, w = z.cf[s], z.g[s]
            denf += np.bincount(idx, weights=w, minlength=n_f)
            numf[0] += np.bincount(idx, weights=w * u[s], minlength=n_f)
            numf[1] += np.bincount(idx, weights=w * v[s], minlength=n_f)
            if z.nom == "SUDBZH250":
                if controle_pos is None:
                    d = (z.lat - 47.7211) ** 2 + ((z.lon + 3.9529) * 0.67) ** 2
                    d = np.where(bon, d, np.inf)
                    controle_pos = np.unravel_index(np.argmin(d), d.shape)
                    controle_xy[:] = [float(z.lat[controle_pos]), float(z.lon[controle_pos])]
                controle.append((float(u[controle_pos]), float(v[controle_pos])))
        with np.errstate(invalid="ignore", divide="ignore"):
            vc = np.where(denc > 0, numc / denc, np.nan).reshape(2, NY, NX)
            vf = np.where(denf > 0, numf / denf, np.nan).reshape(2, NYF, NXF)
        vf = combler_trous(vf, trou)
        simples[:, it, :] = quantifier(vc[:, jc, ic]).T
        # tuiles : (2, NY*3, NX*3) -> (NY, NX, 3, 3, 2)
        q = quantifier(vf).reshape(2, NY, SUB, NX, SUB).transpose(1, 3, 2, 4, 0)
        tuiles[:, :, it, :] = q[jf, if_].reshape(n_fine, SUB * SUB, 2)
        if it % B == B - 1 or it == nt - 1:
            print("  instant %d / %d (%.0f s ecoulees)" % (it + 1, nt, time.time() - t0))
    tuiles = remplir_temps(tuiles)
    simples = remplir_temps(simples)
    print("Courants lus et calcules en %.0f s" % (time.time() - t0))

    # ---- 5. hauteurs d'eau aux ports
    print("Hauteurs d'eau aux ports ...")
    t2 = time.time()
    nxe = k1 - k0 + 1
    ports = []

    def chercher(la, lo, prof_min):
        for z in zones:
            ser = z.serie_niveau(la, lo, k0, k1m, prof_min)
            if ser is not None:
                return ser
        return None

    brut = {}
    for nom, la, lo, z0 in PORTS:
        ser = chercher(la, lo, PROF_MIN)
        if ser is None:
            print("  %s : hors zone ou sur la terre, ignore" % nom)
        else:
            brut[nom] = ser
    ampl = [s_.max() - s_.min() for s_ in brut.values()]
    mediane = float(np.median(ampl)) if ampl else 0.0
    for nom, la, lo, z0 in PORTS:
        if nom not in brut:
            continue
        ser = brut[nom]
        if ser.max() - ser.min() < 0.75 * mediane:
            for pm in (8.0, 15.0, 25.0):
                autre = chercher(la, lo, pm)
                if autre is not None and autre.max() - autre.min() >= 0.75 * mediane:
                    print("  %s : maree trop faible au premier point, point plus profond (>= %.0f m) retenu" % (nom, pm))
                    ser = autre
                    break
            else:
                print("  %s : maree anormalement faible, ignore" % nom)
                continue
        ports.append((nom, la, lo, z0, ser))
        print("  %s : ok" % nom)
    print("Hauteurs d'eau lues en %.0f s" % (time.time() - t2))
    for z in zones:
        z.ds.close()
    return dict(fine=fine, gros=gros, tuiles=tuiles, simples=simples, ports=ports, nxe=nxe,
                t_debut=t_debut, t_fin=t_fin, nt=nt, maintenant=maintenant,
                controle=controle, controle_xy=controle_xy)


def ecrire(R):
    epoch = lambda d: int((d - UNIX0).total_seconds())
    nt, ports, fine, gros = R["nt"], R["ports"], R["fine"], R["gros"]
    out = bytearray()
    out += struct.pack("<4sBBH", b"CMAF", 2, len(ports), 0)
    out += struct.pack("<IIHHHHffffffBBHII", epoch(R["maintenant"]), epoch(R["t_debut"]), PAS_MIN, nt,
                       NY, NX, LAT_MIN, LON_MIN, DLAT, DLON, UNITE, 0.0, SUB, 0, 0, int(fine.sum()), int(gros.sum()))
    for nom, la, lo, z0, ser in ports:
        n = R["nxe"]
        out += struct.pack("<16sffHHf", nom.encode("ascii"), la, lo, n, 15, z0)
    for nom, la, lo, z0, ser in ports:
        s = np.clip(np.rint(ser[:R["nxe"]] * 100), -32000, 32000).astype("<i2")
        out += s.tobytes()
    # table d'adresses : une par case grossiere ; bit 31 = case fine
    taille = np.zeros(NY * NX, np.int64)
    taille[fine.ravel()] = SUB * SUB * nt * 2
    taille[gros.ravel()] = nt * 2
    debut = np.cumsum(taille) - taille
    table = np.full(NY * NX, AUCUNE, np.uint32)
    present = taille > 0
    table[present] = debut[present].astype(np.uint32)
    table[fine.ravel()] |= np.uint32(0x80000000)
    out += table.astype("<u4").tobytes()
    donnees = np.empty(int(taille.sum()), np.int8)
    jf, if_ = np.where(fine)
    for n, (j, i) in enumerate(zip(jf, if_)):
        o = debut[j * NX + i]
        donnees[o:o + SUB * SUB * nt * 2] = R["tuiles"][n].reshape(-1)
    jc, ic = np.where(gros)
    for n, (j, i) in enumerate(zip(jc, ic)):
        o = debut[j * NX + i]
        donnees[o:o + nt * 2] = R["simples"][n].reshape(-1)
    out += donnees.tobytes()
    return bytes(out)


def fichier_marees(R):
    """Pleines et basses mers en clair (JSON), hauteurs au-dessus du zero hydrographique."""
    z0t = REF + dt.timedelta(seconds=0)
    ports = {}
    t_init = R["t_debut"]
    for nom, la, lo, z0, ser in R["ports"]:
        ex = extremes(ser, (t_init - UNIX0).total_seconds(), z0)
        ports[nom] = {
            "niveau_moyen_m": z0,
            "extremes": [{
                "type": typ,
                "utc": (UNIX0 + dt.timedelta(seconds=ep)).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "heure_legale": heure_france((UNIX0 + dt.timedelta(seconds=ep)).replace(tzinfo=None)).strftime("%d/%m %H:%M"),
                "hauteur_m": round(h, 2)} for typ, ep, h in ex],
        }
    return {
        "calcule_utc": R["maintenant"].strftime("%Y-%m-%dT%H:%M:%SZ"),
        "reference": "hauteur au-dessus du zero hydrographique (zero des cartes) = niveau du modele + niveau moyen du port",
        "source": "Ifremer / PREVIMER MARS2D (niveau d'eau, avec effets meteo) ; niveau moyen des ports : annuaire des marees",
        "avertissement": "prevision de modele : peut s'ecarter de l'annuaire (meteo, amplitude) ; indicatif, pas pour la securite",
        "ports": ports,
    }


# ------------------------------------------------ relecture (comme le bateau)
class Lecteur:
    def __init__(self, octets):
        mg, ver, npo, _ = struct.unpack_from("<4sBBH", octets, 0)
        assert mg == b"CMAF" and ver == 2
        p = 8
        fmt = "<IIHHHHffffffBBHII"
        (self.gen, self.t0, self.pas, self.nt, self.ny, self.nx, self.lat0, self.lon0, self.dlat, self.dlon,
         self.unite, _, self.sub, _, _, self.n_fine, self.n_gros) = struct.unpack_from(fmt, octets, p)
        p += struct.calcsize(fmt)
        self.ports = []
        for _i in range(npo):
            nom, la, lo, n, pas, z0 = struct.unpack_from("<16sffHHf", octets, p)
            self.ports.append([nom.split(b"\0")[0].decode(), la, lo, n, pas, z0, None])
            p += struct.calcsize("<16sffHHf")
        for pr in self.ports:
            pr[6] = np.frombuffer(octets, "<i2", pr[3], p)
            p += 2 * pr[3]
        self.table = np.frombuffer(octets, "<u4", self.ny * self.nx, p).reshape(self.ny, self.nx)
        p += 4 * self.ny * self.nx
        self.data = np.frombuffer(octets, np.int8, len(octets) - p, p)

    def case(self, jf, if_, k):
        """(u, v) bruts (int8) de la case fine (jf, if_) a l'instant k, ou None (terre / hors zone)."""
        s = self.sub
        j, a = divmod(jf, s)
        i, b = divmod(if_, s)
        if not (0 <= j < self.ny and 0 <= i < self.nx):
            return None
        o = int(self.table[j, i])
        if o == AUCUNE:
            return None
        if o >> 31:
            q = (o & 0x7FFFFFFF) + ((a * s + b) * self.nt + k) * 2
        else:
            q = o + k * 2
        c = self.data[q:q + 2]
        return None if c[0] == TERRE else c

    def courant(self, lat, lon, epoch):
        """(vitesse E, vitesse N) en m/s, ou None si terre / hors prevision."""
        x = (epoch - self.t0) / 60.0 / self.pas
        if x < 0 or x > self.nt - 1:
            return None
        k = min(int(x), self.nt - 2) if self.nt > 1 else 0
        fk = x - k
        fy = (lat - self.lat0) / (self.dlat / self.sub) - 0.5
        fx = (lon - self.lon0) / (self.dlon / self.sub) - 0.5
        j, i = int(np.floor(fy)), int(np.floor(fx))
        ay, ax = fy - j, fx - i
        tot, poids = np.zeros(2), 0.0
        for dj, di, w in ((0, 0, (1 - ay) * (1 - ax)), (0, 1, (1 - ay) * ax),
                          (1, 0, ay * (1 - ax)), (1, 1, ay * ax)):
            c0 = self.case(j + dj, i + di, k)
            c1 = self.case(j + dj, i + di, min(k + 1, self.nt - 1))
            if c0 is None or c1 is None:
                continue
            tot += w * ((1 - fk) * c0 + fk * c1)
            poids += w
        if poids < 0.25:
            return None
        return tuple(tot / poids * self.unite)


def main():
    R = calculer()
    octets = ecrire(R)
    comp = gzip.compress(octets, 9)
    with open(os.path.join(DOSSIER, "courants_prevision.bin"), "wb") as f:
        f.write(octets)
    with open(os.path.join(DOSSIER, "courants_prevision.bin.gz"), "wb") as f:
        f.write(comp)
    epoch = lambda d: int((d - UNIX0).total_seconds())
    fiche = {
        "format": "CMAF2", "calcule_utc": R["maintenant"].strftime("%Y-%m-%dT%H:%M:%SZ"),
        "debut_utc": R["t_debut"].strftime("%Y-%m-%dT%H:%M:%SZ"),
        "fin_utc": R["t_fin"].strftime("%Y-%m-%dT%H:%M:%SZ"),
        "calcule_epoch": epoch(R["maintenant"]), "fin_epoch": epoch(R["t_fin"]),
        "pas_minutes": PAS_MIN, "grille_grossiere": [NY, NX], "sous_cases": SUB,
        "cases_fines": int(R["fine"].sum()), "cases_grossieres": int(R["gros"].sum()),
        "zone": {"lat_min": LAT_MIN, "lat_max": LAT_MIN + NY * DLAT, "lon_min": LON_MIN, "lon_max": LON_MIN + NX * DLON},
        "taille_octets": len(octets), "taille_gz_octets": len(comp),
        "empreinte_gz_sha256": hashlib.sha256(comp).hexdigest(),
        "empreinte_bin_sha256": hashlib.sha256(octets).hexdigest(),
        "source": "Ifremer / PREVIMER MARS2D (FINIS250, SUDBZH250)",
        "ports": [p[0] for p in R["ports"]],
    }
    with open(os.path.join(DOSSIER, "courants_prevision.json"), "w", encoding="utf-8") as f:
        json.dump(fiche, f, indent=1, ensure_ascii=False)
    with open(os.path.join(DOSSIER, "marees.json"), "w", encoding="utf-8") as f:
        json.dump(fichier_marees(R), f, indent=1, ensure_ascii=False)
    print("")
    print("Fichier : %.1f Mo, compresse : %.1f Mo" % (len(octets) / 1e6, len(comp) / 1e6))

    # relecture comme le fera le bateau, comparee au modele brut pres de Penfret
    lec = Lecteur(octets)
    nt = R["nt"]
    controle, cxy = R["controle"], R["controle_xy"]
    print("Controle au point de mer le plus proche de Penfret (%.3f N, %.3f E) :" % tuple(cxy))
    for it in (0, nt // 2, nt - 1):
        brut = controle[it]
        ep = lec.t0 + it * lec.pas * 60
        r = lec.courant(cxy[0], cxy[1], ep)
        b = np.hypot(*brut) * 1.944
        txt = "terre/hors zone" if r is None else "%.2f nd" % (np.hypot(*r) * 1.944)
        print("  instant %d : brut %.2f nd -> fichier %s" % (it, b, txt))
    print("(de petits ecarts sont normaux : le fichier moyenne les mailles du modele en cases de ~260 m)")


if __name__ == "__main__":
    main()
