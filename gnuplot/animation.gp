# Animation (gif) du mouvement des corps
#  - chaque image = un instant t
#  - trait : chemin déjà parcouru par chaque corps (traînée)
#  - rond plein : position du corps à l'instant t
#  - fond gris : le maillage
#
# Utilisation (depuis la racine du projet) :
#   gnuplot gnuplot/animation.gp                 -> une image par pas de temps
#   gnuplot -e "saut=5" gnuplot/animation.gp     -> une image tous les 5 pas (gif plus léger)

if (!exists("dossier")) dossier = "resultats"
if (!exists("saut")) saut = 1        # on garde une ligne de positions.dat sur "saut"
if (!exists("delai")) delai = 5      # temps entre deux images, en centièmes de seconde

# Dossier des images : même nom que le dossier des résultats, avec "figures" à la place de "resultats"
# (resultats -> figures, resultats/troyen -> figures/troyen)
if (!exists("figures")) {
    if (dossier[1:9] eq "resultats") { figures = "figures".dossier[10:*] } else { figures = "figures" }
}
system("mkdir -p ".figures)   # gnuplot ne crée pas les dossiers tout seul

positions = sprintf("%s/positions.dat", dossier)
maillage  = sprintf("%s/maillage.dat", dossier)

# Nombre de corps (colonnes = 1 pour t + 2 par corps) et nombre de lignes (instants)
stats positions nooutput
# STATS_columns n'existe pas dans les anciennes versions de gnuplot :
# on compte les colonnes de la 1re ligne de données avec awk
N = int(system(sprintf("awk '!/^#/ {print (NF-1)/2; exit}' %s", positions)))
nb_lignes = STATS_records

# Cadre fixe : on prend les limites du maillage pour que l'image ne bouge pas
stats maillage using 1:2 nooutput
xmin = STATS_min_x
xmax = STATS_max_x
ymin = STATS_min_y
ymax = STATS_max_y

set terminal gif animate delay delai size 800,700 font ",11"
set output sprintf("%s/animation.gif", figures)

set xlabel "x"
set ylabel "y"
set size ratio -1
set key top right opaque box

# colonnes de positions : t x1 y1 x2 y2 ...  -> corps i en colonnes 2i et 2i+1
do for [k=0:nb_lignes-1:saut] {

    # Instant t de la ligne k (lu dans la 1re colonne)
    stats positions every ::k::k using 1 nooutput
    t = STATS_max

    set title sprintf("Mouvement des corps   t = %.3f", t)

    # Les limites [xmin:xmax][ymin:ymax] sont données dans le plot (et pas avec set xrange)
    # pour ne pas gêner le stats au-dessus
    plot [xmin:xmax][ymin:ymax] maillage with lines lc rgb "#e8e8e8" notitle, \
         for [i=1:N] positions every ::0::k using 2*i:2*i+1 with lines lw 2 lc i notitle, \
         for [i=1:N] positions every ::k::k using 2*i:2*i+1 with points pt 7 ps 2 lc i title sprintf("corps %d", i)
}

unset output
