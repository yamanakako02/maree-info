# maree-courants

Previsions de courants de maree et de hauteur d'eau, d'Ouessant a La Baule,
pour l'instrument de bord Phenomene.

Chaque jour, un calcul automatique (GitHub Actions) lit le modele MARS2D
d'Ifremer, en extrait une grille compacte et la publie sur GitHub Pages :

- `courants_prevision.bin.gz` : fichier telecharge par le bateau (environ 2 Mo)
- `courants_prevision.json`   : date de calcul, periode de validite, tailles

## Source des donnees

Ifremer / PREVIMER, modeles MARS2D FINIS250 et SUDBZH250 (licence ouverte Etalab).
Donnees modifiees (regrillees et compactees).
Previsions de navigation de loisir et de course : ne remplacent ni l'almanach
des marees ni les documents nautiques officiels.

## Fichiers

- `extraire_courants_ifremer.py` : le calcul
- `.github/workflows/calcul-quotidien.yml` : le declenchement quotidien
- `requirements.txt` : bibliotheques Python
