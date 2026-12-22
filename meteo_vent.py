#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""meteo_vent.py - prevision de vent sur 2 jours pour la zone Penmarc'h - Piriac.

Interroge Open-Meteo (gratuit, sans cle, usage non commercial, licence CC-BY 4.0) pour une
dizaine de points en mer, et ecrit un petit fichier meteo.json que le bateau telecharge.
Bibliotheques Python standard uniquement (rien a installer).

Usage :  python meteo_vent.py            -> ecrit meteo.json
         python meteo_vent.py --simule   -> donnees inventees, sans internet (pour tester)
"""
import json, math, sys, time, urllib.parse, urllib.request

# Points de prevision, en mer (nom, latitude, longitude). Le bateau prend le plus proche de sa position.
POINTS = [
    ("Penmarc'h",      47.75, -4.45),
    ("Glenan",         47.70, -3.95),
    ("Groix",          47.62, -3.45),
    ("Quiberon",       47.45, -3.15),
    ("Belle-Ile sud",  47.25, -3.15),
    ("Houat",          47.38, -2.90),
    ("Penestin large", 47.35, -2.55),
    ("Le Croisic",     47.20, -2.60),
]
URL = "https://api.open-meteo.com/v1/forecast"
SORTIE = "meteo.json"
MIN_POINTS = 5            # en dessous, on ne publie rien (le fichier precedent reste en ligne)


def interroger(lat, lon):
    """Une requete Open-Meteo ; renvoie le dictionnaire 'hourly' (3 essais)."""
    q = {
        "latitude": "%.4f" % lat, "longitude": "%.4f" % lon,
        "hourly": "wind_speed_10m,wind_gusts_10m,wind_direction_10m",
        "wind_speed_unit": "kn", "timezone": "Europe/Paris",
        "timeformat": "unixtime", "forecast_days": "2",
    }
    adresse = URL + "?" + urllib.parse.urlencode(q)
    derniere = None
    for essai in range(3):
        try:
            req = urllib.request.Request(adresse, headers={"User-Agent": "maree-info (usage prive, bateau)"})
            with urllib.request.urlopen(req, timeout=30) as r:
                rep = json.loads(r.read().decode("utf-8"))
            if isinstance(rep, list):            # reponse a plusieurs lieux : on prend le premier
                rep = rep[0]
            return rep["hourly"]
        except Exception as e:                   # reseau, JSON, cle manquante...
            derniere = e
            time.sleep(2 * (essai + 1))
    raise RuntimeError(str(derniere))


def simuler(lat, lon):
    """Donnees inventees (test hors ligne) : brise qui tourne et monte dans la journee."""
    t0 = int(time.time()) // 86400 * 86400 - 3600
    t = [t0 + 3600 * i for i in range(48)]
    v = [8 + 6 * math.sin(i / 7.0 + lon) for i in range(48)]
    return {"time": t, "wind_speed_10m": v,
            "wind_gusts_10m": [x * 1.35 for x in v],
            "wind_direction_10m": [(200 + 4 * i) % 360 for i in range(48)]}


def arrondir(liste, nd):
    """Liste de nombres arrondis ; les trous (None) restent None -> null dans le JSON."""
    out = []
    for x in liste:
        if x is None or (isinstance(x, float) and math.isnan(x)):
            out.append(None)
        else:
            out.append(int(round(x)) if nd == 0 else round(float(x), nd))
    return out


def construire(recuperer):
    pts, t0, n = [], None, None
    for nom, lat, lon in POINTS:
        try:
            h = recuperer(lat, lon)
            t = [int(x) for x in h["time"]]
            if len(t) < 24 or any(t[i + 1] - t[i] != 3600 for i in range(len(t) - 1)):
                raise ValueError("pas de temps inattendu")
            v, g, d = h["wind_speed_10m"], h["wind_gusts_10m"], h["wind_direction_10m"]
            if not (len(v) == len(g) == len(d) == len(t)):
                raise ValueError("series de longueurs differentes")
            if t0 is None:
                t0, n = t[0], len(t)
            elif t[0] != t0 or len(t) != n:
                raise ValueError("horaires differents des autres points")
            pts.append({"nom": nom, "lat": lat, "lon": lon,
                        "vent": arrondir(v, 1), "raf": arrondir(g, 1), "dir": arrondir(d, 0)})
            print("  ok   %-15s vent %4.1f a %4.1f nd" % (nom, min(x for x in v if x is not None), max(x for x in v if x is not None)))
        except Exception as e:
            print("  ECHEC %-14s %s" % (nom, e))
        time.sleep(0.4)                          # on reste poli avec le serveur
    if len(pts) < MIN_POINTS:
        raise SystemExit("Seulement %d point(s) sur %d : rien n'est publie." % (len(pts), len(POINTS)))
    return {"source": "Open-Meteo.com (CC-BY 4.0) - prevision de vent a 10 m",
            "genere": int(time.time()), "unite": "nd", "t0": t0, "pas": 3600, "n": n, "points": pts}


if __name__ == "__main__":
    simule = "--simule" in sys.argv
    print("Meteo vent - %s" % ("SIMULATION (donnees inventees)" if simule else "Open-Meteo"))
    doc = construire(lambda la, lo: simuler(la, lo) if simule else interroger(la, lo))
    with open(SORTIE, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, separators=(",", ":"))
    import os
    print("\n%d point(s), %d heures, %d octets -> %s" % (len(doc["points"]), doc["n"], os.path.getsize(SORTIE), SORTIE))
