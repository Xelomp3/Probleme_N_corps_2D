# Potentiel gravitationnel phi, solution de lap(phi) = 4 pi G rho
#  - couleur : valeur de phi dans chaque triangle (constante par triangle, volumes finis)
#  - points numérotés : les corps
#
# Utilisation (depuis la racine du projet) :
#   gnuplot gnuplot/potentiel.gp                 -> lit resultats/*_0.dat
#   gnuplot -e "n=10" gnuplot/potentiel.gp       -> lit resultats/*_10.dat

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
set output sprintf("%s/potentiel_%d.png", figures, n)

set title sprintf("Potentiel gravitationnel {/Symbol f} (pas n = %d)", n)
set xlabel "x"
set ylabel "y"
set size ratio -1
set style fill solid 1.0 noborder
set autoscale fix
set key top right opaque box
set palette defined (0 "#0d0887", 1 "#7e03a8", 2 "#cc4778", 3 "#f89540", 4 "#f0f921")
set cblabel "{/Symbol f}"

# colonnes de triangles : x y rho phi |g|
# colonnes de corps     : x y vx vy m ax ay
# Les triangles sont tracés deux fois (remplis + contour de la même couleur)
# pour cacher les fines lignes blanches entre triangles voisins
plot triangles using 1:2:4 with filledcurves closed fc palette notitle, \
     triangles using 1:2:4 with lines lc palette lw 1 notitle, \
     corps using 1:2 with points pt 7 ps 1.8 lc rgb "white" notitle, \
     corps using 1:2 with points pt 6 ps 1.8 lc rgb "black" title "corps", \
     corps using 1:2:(sprintf("%d", $0+1)) with labels offset 1.2,1.2 font ",12" tc rgb "white" notitle
