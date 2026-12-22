# maree-courants

Previsions de courants de maree et de hauteur d'eau, d'Ouessant a La Baule,
pour l'instrument de bord Phenomene.

Chaque jour, un calcul automatique (GitHub Actions) lit le modele MARS2D
d'Ifremer, en extrait une grille compacte et la publie sur GitHub Pages :

- `courants_prevision.bin.gz` : fichier telecharge par le bateau (environ 2 Mo)
- `courants_prevision.json`   : date de calcul, periode de validite, tailles
- `meteo.json`                : prevision de vent sur 2 jours (8 points en mer), mise a jour toutes les 3 h

## Source des donnees

Ifremer / PREVIMER, modeles MARS2D FINIS250 et SUDBZH250 (licence ouverte Etalab).
Donnees modifiees (regrillees et compactees).
Previsions de navigation de loisir et de course : ne remplacent ni l'almanach
des marees ni les documents nautiques officiels.

## Meteo

Le vent (moyen, rafales, direction a 10 m) vient d'Open-Meteo.com, licence CC-BY 4.0
(usage non commercial). Prevision : elle ne remplace pas le bulletin Meteo-France.

## Fichiers

- `extraire_courants_ifremer.py` : le calcul des courants
- `meteo_vent.py` : la prevision de vent (bibliotheques Python standard seulement)
- `.github/workflows/calcul-quotidien.yml` : le declenchement quotidien
- `requirements.txt` : bibliotheques Python
