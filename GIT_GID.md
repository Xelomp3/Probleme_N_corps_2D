# Aide-mémoire Git : projet N corps

## Début de session
```bash
cd ~/chemin/vers/n-body-2d
git pull                    # récupère les dernières modifs depuis GitHub
```

## Pendant le travail
```bash
git status                  # voir ce qui a changé
git diff                    # voir le détail des modifs (pas encore ajoutées)
```

## Enregistrer ses modifs (commit)
```bash
git add fichier.cpp         # ajoute un fichier précis
git add .                   # ou ajoute tout
git commit -m "Message clair : ce que j'ai fait"
```

## Envoyer sur GitHub
```bash
git push
```

## Le cycle normal
```
pull → coder → status → add → commit → push
```

---

## Historique
```bash
git log --oneline           # liste des commits
git log --oneline --graph   # avec l'arbre des branches
```

## Annuler
```bash
git restore fichier.cpp           # annule les modifs non ajoutées d'un fichier
git restore --staged fichier.cpp  # retire un fichier du add (garde les modifs)
git commit --amend -m "Nouveau message"  # corrige le dernier commit (avant push !)
```

## Branches (pour tester une idée sans casser main)
```bash
git switch -c nom-branche       # crée une branche et passe dessus
git switch main                 # revient sur main
git merge nom-branche           # fusionne la branche dans main (depuis main)
git push -u origin nom-branche  # premier push d'une nouvelle branche
git branch -d nom-branche       # supprime la branche une fois fusionnée
```

## Ignorer des fichiers
À mettre dans `.gitignore` :
```
build/
*.o
*.exe
*.vtk
*.dat
```

## Bonnes pratiques
- Fais un `git pull` avant de commencer.
- Fais des petits commits fréquents, chacun avec un message qui dit **quoi** a changé.
- Ne commite jamais de binaires ni de gros fichiers de résultats.
- Vérifie avec `git status` avant chaque `git add .`.
