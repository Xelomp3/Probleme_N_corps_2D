# Comparaison des schémas en temps sur les invariants, pour une configuration
#  - (E - E0) / Ec(0), (Lz - Lz0) / |Lz0| et |P - P0| pour EulerExplicit, RK3, RK4 et leapfrog
#  - un schéma dont le dossier n'existe pas est ignoré
#
# Utilisation (depuis la racine du projet) :
#   gnuplot -e "config='binaire'" gnuplot/comparaison_invariants.gp

if (!exists("config")) config = "binaire"
if (!exists("schemas")) schemas = "EulerExplicit RK3 RK4 leapfrog"

figures = sprintf("figures/%s", config)
system("mkdir -p ".figures)

# Même traitement que invariants.gp ; colonnes : t  dE/Ec0  dLz/|Lz0|  |dP|
ecarts(s) = sprintf("< awk '!/^#/ { if (!n) { Ec0=$2; E0=$4; Px0=$5; Py0=$6; L0=$7; \
    aL=(L0<0?-L0:L0); if (aL==0) aL=1; n=1 } \
    print $1, ($4-E0)/Ec0, ($7-L0)/aL, sqrt(($5-Px0)^2+($6-Py0)^2) }' resultats/%s/%s/invariants.dat 2>/dev/null", config, s)

set terminal pngcairo size 1500,500 font ",11"
set output sprintf("%s/comparaison_invariants.png", figures)

set multiplot layout 1,3 title sprintf("Comparaison des schémas en temps : %s", config) font ",14" noenhanced
set grid
set xlabel "t"
set key top left opaque box
set format y "%.1e"

set title "Énergie : (E - E_0) / E_c(0)"
plot for [s in schemas] ecarts(s) using 1:2 with lines lw 2 title s noenhanced

set title "Moment cinétique : (L_z - L_{z0}) / |L_{z0}|"
plot for [s in schemas] ecarts(s) using 1:3 with lines lw 2 title s noenhanced

set title "Quantité de mouvement : |P - P_0|"
plot for [s in schemas] ecarts(s) using 1:4 with lines lw 2 title s noenhanced

unset multiplot
