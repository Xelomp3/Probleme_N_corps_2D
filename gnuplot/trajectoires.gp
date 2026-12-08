# Trajectoires des corps au cours du temps
#  - une ligne par corps : positions successives lues dans positions.dat
#  - rond vide : position initiale, rond plein : position finale
#  - fond gris : le maillage
#
# Utilisation (depuis la racine du projet) :
#   gnuplot gnuplot/trajectoires.gp

if (!exists("dossier")) dossier = "resultats"

# Dossier des images : même nom que le dossier des résultats, avec "figures" à la place de "resultats"
# (resultats -> figures, resultats/troyen -> figures/troyen)
if (!exists("figures")) {
    if (dossier[1:9] eq "resultats") { figures = "figures".dossier[10:*] } else { figures = "figures" }
}
system("mkdir -p ".figures)   # gnuplot ne crée pas les dossiers tout seul

positions = sprintf("%s/positions.dat", dossier)
maillage  = sprintf("%s/maillage.dat", dossier)

# Nombre de corps : colonnes du fichier = 1 (t) + 2 par corps
stats positions nooutput
# STATS_columns n'existe pas dans les anciennes versions de gnuplot :
# on compte les colonnes de la 1re ligne de données avec awk
N = int(system(sprintf("awk '!/^#/ {print (NF-1)/2; exit}' %s", positions)))

set terminal pngcairo size 1000,850 font ",11"
set output sprintf("%s/trajectoires.png", figures)

set title "Trajectoires des corps"
set xlabel "x"
set ylabel "y"
set size ratio -1
set autoscale fix
set key top right opaque box

# colonnes de positions : t x1 y1 x2 y2 ...  -> corps i en colonnes 2i et 2i+1
plot maillage with lines lc rgb "#e8e8e8" notitle, \
     for [i=1:N] positions using 2*i:2*i+1 with lines lw 2 lc i title sprintf("corps %d", i), \
     for [i=1:N] positions every ::0::0 using 2*i:2*i+1 with points pt 6 ps 1.8 lc i notitle, \
     for [i=1:N] positions using 2*i:2*i+1 every ::STATS_records-1 with points pt 7 ps 1.8 lc i notitle
