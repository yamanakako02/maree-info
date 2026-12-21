# -*- coding: utf-8 -*-
"""
extraire_courants_ifremer.py
Lit la prevision de courant des modeles Ifremer MARS2D (Finistere + Bretagne
Sud, 250 m), garde les heures a venir, ramene tout sur une grille reguliere
plus grossiere, et ecrit un petit fichier compact pour le bateau.

Resultats (a cote du script) :
    courants_prevision.bin      fichier pour le bateau
    courants_prevision.bin.gz   le meme, compresse (ce qui sera telecharge)
    courants_prevision.json     petite fiche : date de calcul, validite, taille

Utilisation :   python extraire_courants_ifremer.py
Besoin :        pip install netCDF4 numpy

Ce meme script servira ensuite, tel quel, au calcul quotidien automatique.
"""
import os
import sys
import gzip
import json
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

# Zone couverte : d'Ouessant a La Baule
LAT_MIN, LAT_MAX = 47.20, 48.60
LON_MIN, LON_MAX = -5.60, -2.20
# Finesse de la grille du fichier (environ 780 m)
DLAT = 0.007
DLON = 0.0105
# Duree et pas de temps
HEURES_AVANT = 1       # on garde 1 h de passe
HEURES_APRES = 72      # jusqu'a 72 h dans le futur (la prevision s'arrete d'elle-meme a sa fin)
PAS_MIN = 30           # pas de temps du fichier (multiple de 15)
UNITE = 0.05           # m/s par unite entiere (precision 0,1 nd)
TERRE = -128
PROF_MIN = 4.0         # profondeur minimale (m) du point choisi pour la hauteur d'eau

PORTS = [  # (nom, latitude, longitude) : hauteur d'eau toutes les 15 min
    ("Camaret", 48.280, -4.595), ("Brest", 48.383, -4.495),
    ("Audierne", 48.015, -4.540), ("Concarneau", 47.868, -3.915),
    ("Glenan", 47.721, -3.953), ("Lorient", 47.715, -3.352),
    ("La Trinite", 47.585, -3.030), ("Le Palais", 47.348, -3.152),
    ("Le Croisic", 47.293, -2.512),
]

NY = int(round((LAT_MAX - LAT_MIN) / DLAT))
NX = int(round((LON_MAX - LON_MIN) / DLON))
REF = dt.datetime(1900, 1, 1, tzinfo=dt.timezone.utc)
UNIX0 = dt.datetime(1970, 1, 1, tzinfo=dt.timezone.utc)


def ouvrir(nom, url):
    if LOCAL:
        return netCDF4.Dataset(os.path.join(LOCAL, nom + ".nc"))
    return netCDF4.Dataset(url)


def vers_centre(a, axe):
    """U et V sont decales d'une demi-maille : on les ramene au centre."""
    a = np.ma.filled(a, np.nan).astype(float)
    b = np.roll(a, 1, axis=axe)
    return np.where(np.isnan(a), b, np.where(np.isnan(b), a, 0.5 * (a + b)))


class Zone:
    def __init__(self, nom, url):
        t0 = time.time()
        self.nom = nom
        self.ds = ouvrir(nom, url)
        n_t = len(self.ds.variables["time"])
        self.off = max(0, n_t - 20000)          # on ne lit que la fin (~200 jours)
        self.temps = np.array(self.ds.variables["time"][self.off:])
        lat = np.array(self.ds.variables["latitude"][:])
        lon = np.array(self.ds.variables["longitude"][:])
        dedans = ((lat >= LAT_MIN - 0.02) & (lat <= LAT_MAX + 0.02) &
                  (lon >= LON_MIN - 0.03) & (lon <= LON_MAX + 0.03))
        jj, ii = np.where(dedans)
        self.j0, self.j1 = max(jj.min() - 1, 0), jj.max() + 2
        self.i0, self.i1 = max(ii.min() - 1, 0), ii.max() + 2
        self.lat = lat[self.j0:self.j1, self.i0:self.i1]
        self.lon = lon[self.j0:self.j1, self.i0:self.i1]
        # profondeur du modele (pour eviter les zones qui assechent aux ports)
        if "H0" in self.ds.variables:
            self.prof = np.ma.filled(self.ds.variables["H0"][self.j0:self.j1, self.i0:self.i1],
                                     np.nan).astype(float)
        else:
            self.prof = None
        # case de la grille du fichier ou tombe chaque point du modele
        iy = np.floor((self.lat - LAT_MIN) / DLAT).astype(int)
        ix = np.floor((self.lon - LON_MIN) / DLON).astype(int)
        ok = (iy >= 0) & (iy < NY) & (ix >= 0) & (ix < NX)
        self.cible = np.where(ok, iy * NX + ix, -1)
        print("  %s : %d x %d points utilises (ouvert en %.0f s)" % (
            nom, self.j1 - self.j0, self.i1 - self.i0, time.time() - t0))

    def lire_bloc(self, ka, kb, stride):
        """Plusieurs instants d'un coup (une seule requete par variable)."""
        s = (slice(ka, kb + 1, stride), slice(self.j0, self.j1), slice(self.i0, self.i1))
        u = vers_centre(self.ds.variables["U"][s], 2)
        v = vers_centre(self.ds.variables["V"][s], 1)
        return u, v

    def serie_niveau(self, lat, lon, k0, k1, prof_min=4.0):
        """Hauteur d'eau (m) au point de mer le plus proche, du pas k0 a k1."""
        d = (self.lat - lat) ** 2 + ((self.lon - lon) * 0.67) ** 2
        if np.nanmin(d) > 0.05 ** 2:
            return None
        if self.prof is not None:      # on evite les fonds < 4 m (estrans qui assechent)
            d = np.where(self.prof >= prof_min, d, np.inf)
        ordre = np.argsort(d, axis=None)[:25]
        for o in ordre:
            if not np.isfinite(d.flat[o]) or d.flat[o] > 0.06 ** 2:
                break
            j, i = np.unravel_index(o, d.shape)
            ser = self.ds.variables["XE"][k0:k1 + 1, self.j0 + j, self.i0 + i]
            ser = np.ma.filled(ser, np.nan).astype(float)
            # serie valable : pas de trou, et amplitude de marée plausible
            if np.isfinite(ser).all() and (ser.max() - ser.min()) > 1.5:
                return ser
        return None


def choisir_pas(zones, maintenant):
    t = zones[0].temps
    debut = (maintenant - dt.timedelta(hours=HEURES_AVANT) - REF).total_seconds()
    fin = (maintenant + dt.timedelta(hours=HEURES_APRES) - REF).total_seconds()
    k0 = int(np.searchsorted(t, debut))
    k1 = int(min(np.searchsorted(t, fin, side="right") - 1, len(t) - 1))
    for z in zones[1:]:
        if z.off != zones[0].off or len(z.temps) != len(t) or abs(z.temps[k0] - t[k0]) > 1 or abs(z.temps[k1] - t[k1]) > 1:
            print("Les deux modeles n'ont pas le meme axe de temps : arret.")
            sys.exit(1)
    if k1 <= k0:
        print("Pas de prevision disponible apres l'instant demande.")
        sys.exit(1)
    stride = max(1, PAS_MIN // 15)
    off = zones[0].off
    return k0 + off, k1 + off, stride


def calculer():
    maintenant = dt.datetime.now(dt.timezone.utc)
    print("Ouverture des modeles Ifremer ...")
    zones = [Zone(n, u) for n, u in ZONES]
    k0, k1, stride = choisir_pas(zones, maintenant)
    ks = list(range(k0, k1 + 1, stride))
    nt = len(ks)
    off = zones[0].off
    t_debut = REF + dt.timedelta(seconds=float(zones[0].temps[k0 - off]))
    t_fin = REF + dt.timedelta(seconds=float(zones[0].temps[ks[-1] - off]))
    print("Prevision gardee : du %s au %s UTC, %d instants" % (
        t_debut.strftime("%d/%m %H:%M"), t_fin.strftime("%d/%m %H:%M"), nt))
    est = NY * NX * nt * 2 / 1e6
    print("Grille %d x %d, taille avant compression environ %.1f Mo" % (NY, NX, est))

    donnees = np.full((NY, NX, nt, 2), TERRE, dtype=np.int8)
    n = NY * NX
    # point de controle : mer proche de Penfret, valeur brute du modele
    controle = []
    controle_xy = [0.0, 0.0]
    t0 = time.time()
    B = 12   # nombre d'instants lus en une seule requete
    blocs = {}
    for it, k in enumerate(ks):
        if it % B == 0:
            ib = min(it + B, nt)
            blocs = {z.nom: z.lire_bloc(ks[it], ks[ib - 1], stride) for z in zones}
        m = it % B
        somme = np.zeros((2, n))
        compte = np.zeros(n)
        for z in zones:
            u = blocs[z.nom][0][m]
            v = blocs[z.nom][1][m]
            bon = np.isfinite(u) & np.isfinite(v) & (z.cible >= 0)
            idx = z.cible[bon]
            compte += np.bincount(idx, minlength=n)
            somme[0] += np.bincount(idx, weights=u[bon], minlength=n)
            somme[1] += np.bincount(idx, weights=v[bon], minlength=n)
            if z.nom == "SUDBZH250":
                if it == 0:
                    d = (z.lat - 47.7211) ** 2 + ((z.lon + 3.9529) * 0.67) ** 2
                    d = np.where(bon, d, np.inf)
                    controle_pos = np.unravel_index(np.argmin(d), d.shape)
                    controle_xy[:] = [float(z.lat[controle_pos]), float(z.lon[controle_pos])]
                controle.append((float(u[controle_pos]), float(v[controle_pos])))
        mer = compte > 0
        moy = np.zeros((2, n))
        moy[:, mer] = somme[:, mer] / compte[mer]
        q = np.clip(np.rint(moy / UNITE), -127, 127).astype(np.int8)
        for c in range(2):
            tmp = np.where(mer, q[c], TERRE).astype(np.int8)
            donnees[:, :, it, c] = tmp.reshape(NY, NX)
        if it % B == B - 1 or it == nt - 1:
            print("  instant %d / %d (%.0f s ecoulees)" % (it + 1, nt, time.time() - t0))

    print("Courants lus et calcules en %.0f s" % (time.time() - t0))
    # hauteurs d'eau aux ports (toutes les 15 min)
    print("Hauteurs d'eau aux ports ...")
    t1 = time.time()
    nxe = k1 - k0 + 1
    ports = []

    def chercher(la, lo, prof_min):
        for z in zones:
            ser = z.serie_niveau(la, lo, k0, k1, prof_min)
            if ser is not None:
                return ser
        return None

    brut = {}
    for nom, la, lo in PORTS:
        ser = chercher(la, lo, PROF_MIN)
        if ser is None:
            print("  %s : hors zone ou sur la terre, ignore" % nom)
        else:
            brut[nom] = (la, lo, ser)
    # amplitude de maree attendue : mediane des ports. Un port dont la marée est
    # trop faible est probablement sur un fond qui asseche : on cherche plus profond.
    ampl = [s_.max() - s_.min() for (_, _, s_) in brut.values()]
    mediane = float(np.median(ampl)) if ampl else 0.0
    for nom, la, lo in PORTS:
        if nom not in brut:
            continue
        la, lo, ser = brut[nom]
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
        ports.append((nom, la, lo, np.clip(np.rint(ser * 100), -32000, 32000).astype(np.int16)))
        print("  %s : ok" % nom)
    print("Hauteurs d'eau lues en %.0f s" % (time.time() - t1))
    for z in zones:
        z.ds.close()
    return donnees, ports, t_debut, t_fin, nt, nxe, maintenant, controle, controle_xy


def ecrire(donnees, ports, t_debut, nt, nxe, maintenant):
    epoch = lambda d: int((d - UNIX0).total_seconds())
    out = bytearray()
    out += struct.pack("<4sBBH", b"CMAF", 1, len(ports), 0)
    out += struct.pack("<IIHHHHffffff", epoch(maintenant), epoch(t_debut), PAS_MIN, nt,
                       NY, NX, LAT_MIN, LON_MIN, DLAT, DLON, UNITE, 0.0)
    for nom, la, lo, ser in ports:
        out += struct.pack("<16sffHH", nom.encode("ascii"), la, lo, len(ser), 15)
    for nom, la, lo, ser in ports:
        out += ser.astype("<i2").tobytes()
    out += donnees.tobytes()
    return bytes(out)


# ------------------------------------------------ relecture (comme le bateau)
class Lecteur:
    def __init__(self, octets):
        mg, ver, npo, _ = struct.unpack_from("<4sBBH", octets, 0)
        assert mg == b"CMAF" and ver == 1
        p = 8
        (self.gen, self.t0, self.pas, self.nt, self.ny, self.nx,
         self.lat0, self.lon0, self.dlat, self.dlon, self.unite, _) = struct.unpack_from("<IIHHHHffffff", octets, p)
        p += struct.calcsize("<IIHHHHffffff")
        self.ports = []
        for _i in range(npo):
            nom, la, lo, n, pas = struct.unpack_from("<16sffHH", octets, p)
            self.ports.append([nom.split(b"\0")[0].decode(), la, lo, n, pas, None])
            p += struct.calcsize("<16sffHH")
        for pr in self.ports:
            pr[5] = np.frombuffer(octets, "<i2", pr[3], p)
            p += 2 * pr[3]
        self.d = np.frombuffer(octets, np.int8, self.ny * self.nx * self.nt * 2, p).reshape(
            self.ny, self.nx, self.nt, 2)

    def courant(self, lat, lon, epoch):
        """(vitesse E, vitesse N) en m/s, ou None si terre / hors prevision."""
        x = (epoch - self.t0) / 60.0 / self.pas
        if x < 0 or x > self.nt - 1:
            return None
        k = min(int(x), self.nt - 2) if self.nt > 1 else 0
        fk = x - k
        fy = (lat - self.lat0) / self.dlat - 0.5
        fx = (lon - self.lon0) / self.dlon - 0.5
        j, i = int(np.floor(fy)), int(np.floor(fx))
        if j < 0 or i < 0 or j + 1 >= self.ny or i + 1 >= self.nx:
            return None
        ay, ax = fy - j, fx - i
        tot = np.zeros(2)
        poids = 0.0
        for dj, di, w in ((0, 0, (1 - ay) * (1 - ax)), (0, 1, (1 - ay) * ax),
                          (1, 0, ay * (1 - ax)), (1, 1, ay * ax)):
            c0, c1 = self.d[j + dj, i + di, k], self.d[j + dj, i + di, min(k + 1, self.nt - 1)]
            if c0[0] == TERRE or c1[0] == TERRE:
                continue
            tot += w * ((1 - fk) * c0 + fk * c1)
            poids += w
        if poids < 0.25:
            return None
        return tuple(tot / poids * self.unite)


def main():
    donnees, ports, t_debut, t_fin, nt, nxe, maintenant, controle, controle_xy = calculer()
    octets = ecrire(donnees, ports, t_debut, nt, nxe, maintenant)
    comp = gzip.compress(octets, 9)
    with open(os.path.join(DOSSIER, "courants_prevision.bin"), "wb") as f:
        f.write(octets)
    with open(os.path.join(DOSSIER, "courants_prevision.bin.gz"), "wb") as f:
        f.write(comp)
    epoch = lambda d: int((d - UNIX0).total_seconds())
    fiche = {
        "format": "CMAF1", "calcule_utc": maintenant.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "debut_utc": t_debut.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "fin_utc": t_fin.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "calcule_epoch": epoch(maintenant), "fin_epoch": epoch(t_fin),
        "pas_minutes": PAS_MIN, "grille": [NY, NX], "taille_octets": len(octets),
        "taille_gz_octets": len(comp), "source": "Ifremer / PREVIMER MARS2D (FINIS250, SUDBZH250)",
        "ports": [p[0] for p in ports],
    }
    with open(os.path.join(DOSSIER, "courants_prevision.json"), "w", encoding="utf-8") as f:
        json.dump(fiche, f, indent=1, ensure_ascii=False)
    print("")
    print("Fichier : %.1f Mo, compresse : %.1f Mo" % (len(octets) / 1e6, len(comp) / 1e6))

    # relecture comme le fera le bateau, comparee au modele brut pres de Penfret
    lec = Lecteur(octets)
    print("Controle au point de mer le plus proche de Penfret (%.3f N, %.3f E) :" % tuple(controle_xy))
    for it in (0, nt // 2, nt - 1):
        brut = controle[it]
        ep = lec.t0 + it * lec.pas * 60
        r = lec.courant(controle_xy[0], controle_xy[1], ep)
        b = np.hypot(*brut) * 1.944
        txt = "terre/hors zone" if r is None else "%.2f nd" % (np.hypot(*r) * 1.944)
        print("  instant %d : brut %.2f nd -> fichier %s" % (it, b, txt))
    print("(de petits ecarts sont normaux : le fichier moyenne des mailles de 250 m en cases de 780 m)")


if __name__ == "__main__":
    main()
