# Norme du champ de gravité |g|, avec g = -grad(phi)
#  - couleur : |g| dans chaque triangle, en échelle log (le champ varie en 1/r autour d'un corps)
#  - la couleur est saturée près des corps : c'est là que le champ est le plus fort
#  - points numérotés : les corps
#
# Utilisation (depuis la racine du projet) :
#   gnuplot gnuplot/norme_champ.gp
#   gnuplot -e "n=10" gnuplot/norme_champ.gp

if (!exists("dossier")) dossier = "resultats"
if (!exists("n")) n = 0

# Dossier des images : même nom que le dossier des résultats, avec "figures" à la place de "resultats"
# (resultats -> figures, resultats/troyen -> figures/troyen)
if (!exists("figures")) {
    if (dossier[1:9] eq "resultats") { figures = "figures".dossier[10:*] } else { figures = "figures" }
}
system("mkdir -p ".figures)   # gnuplot ne crée pas les dossiers tout seul

triangles = sprintf("%s/triangles_%d.dat", dossier, n)
corps     = sprintf("%s/corps_%d.dat", dossier, n)

set terminal pngcairo size 1000,850 font ",11"
set output sprintf("%s/norme_champ_%d.png", figures, n)

set title sprintf("Norme du champ de gravité |g| (pas n = %d)", n)
set xlabel "x"
set ylabel "y"
set size ratio -1
set style fill solid 1.0 noborder
set autoscale fix
set key top right opaque box
set palette defined (0 "#000004", 1 "#420a68", 2 "#932667", 3 "#dd513a", 4 "#fca50a", 5 "#fcffa4")
set logscale cb
set format cb "10^{%L}"
set cblabel "|g|"

# colonnes de triangles : x y rho phi |g|
# Les triangles sont tracés deux fois (remplis + contour de la même couleur)
# pour cacher les fines lignes blanches entre triangles voisins
plot triangles using 1:2:5 with filledcurves closed fc palette notitle, \
     triangles using 1:2:5 with lines lc palette lw 1 notitle, \
     corps using 1:2 with points pt 7 ps 1.8 lc rgb "white" notitle, \
     corps using 1:2 with points pt 6 ps 1.8 lc rgb "black" title "corps", \
     corps using 1:2:(sprintf("%d", $0+1)) with labels offset 1.2,1.2 font ",12" tc rgb "white" notitle
