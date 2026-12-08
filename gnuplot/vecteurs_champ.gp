# Direction du champ de gravité g = -grad(phi)
#  - petites flèches : direction de g dans un triangle sur "saut",
#    toutes de même longueur, couleur = |g| (échelle log)
#  - grosses flèches noires : accélération de chaque corps (direction seulement),
#    c'est ce qui sera utilisé pour faire bouger les corps
#  - fond gris : le maillage
#
# Utilisation (depuis la racine du projet) :
#   gnuplot gnuplot/vecteurs_champ.gp
#   gnuplot -e "n=10" gnuplot/vecteurs_champ.gp

if (!exists("dossier")) dossier = "resultats"
if (!exists("n")) n = 0

# Dossier des images : même nom que le dossier des résultats, avec "figures" à la place de "resultats"
# (resultats -> figures, resultats/troyen -> figures/troyen)
if (!exists("figures")) {
    if (dossier[1:9] eq "resultats") { figures = "figures".dossier[10:*] } else { figures = "figures" }
}
system("mkdir -p ".figures)   # gnuplot ne crée pas les dossiers tout seul

champ    = sprintf("%s/champ_%d.dat", dossier, n)
corps    = sprintf("%s/corps_%d.dat", dossier, n)
maillage = sprintf("%s/maillage.dat", dossier)

set terminal pngcairo size 1000,850 font ",11"
set output sprintf("%s/vecteurs_champ_%d.png", figures, n)

set title sprintf("Direction du champ de gravité g (pas n = %d)", n)
set xlabel "x"
set ylabel "y"
set size ratio -1
set autoscale fix
set key top right opaque box
set palette defined (0 "#000004", 1 "#420a68", 2 "#932667", 3 "#dd513a", 4 "#fca50a")
set logscale cb
set format cb "10^{%L}"
set cblabel "|g|"

longueur = 0.25   # longueur des petites flèches
saut     = 7      # on ne trace qu'un triangle sur "saut" pour ne pas surcharger
fleche   = 0.6    # longueur des flèches d'accélération des corps

norme(x, y) = sqrt(x**2 + y**2)

# colonnes de champ : xc yc rho phi gx gy |g|
# colonnes de corps : x y vx vy m ax ay
plot maillage with lines lc rgb "#e0e0e0" notitle, \
     champ every saut using 1:2:(longueur*$5/$7):(longueur*$6/$7):7 \
           with vectors head size 0.06,20 filled lc palette notitle, \
     corps using 1:2:(fleche*$6/norme($6,$7)):(fleche*$7/norme($6,$7)) \
           with vectors head size 0.12,20 filled lw 3 lc rgb "black" title "accélération des corps", \
     corps using 1:2 with points pt 7 ps 1.8 lc rgb "#2a9d8f" title "corps", \
     corps using 1:2:(sprintf("%d", $0+1)) with labels offset -1.2,1.2 font ",12" notitle
