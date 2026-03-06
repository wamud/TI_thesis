import glob
import os

for p in [0, 0.0005, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006]:
    
    d = 2
    rotated = True
    
    thetacoef = 0.25
    phicoef = 0
    sweeps = 2


    if rotated == True:
        extra = 'rotated'
        qubits = d ** 2 + d ** 2 - 1
    else:
        extra = ''
        qubits = 2 * (d ** 2 + (d - 1) ** 2) - 1

    name  = f"d{d}{extra}_{qubits}q_p{p:.4f}_theta{thetacoef:.3f}π_phi{phicoef:.3f}π_sweeps{sweeps}"

    fichiers = glob.glob(f"Results/data/{name}*.dat")

    if len(fichiers) == 0:
        continue

    output_path = f"Results/data/combine_{name}.dat"


    with open(output_path, "w", encoding="utf-8") as sortie:
        for nom in fichiers:
            with open(nom, "r", encoding="utf-8") as f:
                sortie.writelines(f.readlines())
            os.remove(nom)


    print(f"Combined files for p = {p}")

    # with open(output_path, "r", encoding="utf-8") as f:
    #     lignes = f.readlines()

    # erreurs = []
    # compteur_vide = 0

    # for i, ligne in enumerate(lignes):
    #     if ligne.strip() == "":
    #         compteur_vide += 1
    #         if compteur_vide > 1:
    #             erreurs.append(i + 1)  # numéro de ligne où il y a trop de vides
    #     else:
    #         compteur_vide = 0

    # if erreurs:
    #     print("Lignes avec trop de lignes vides avant :", erreurs)
    # else:
    #     print("Aucune erreur détectée : une seule ligne vide entre chaque paragraphe.")
