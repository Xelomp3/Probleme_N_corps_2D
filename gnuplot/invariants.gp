# Invariants du système au cours du temps, pour une simulation
#  - énergies : variations de Ec, Ep et E = Ec + Ep, rapportées à Ec(0)
#  - erreurs relatives : (E - E0) / Ec(0) et (Lz - Lz0) / |Lz0|
#  - quantité de mouvement : Px - Px0 et Py - Py0
#  - centre de masse : xG - xG0 et yG - yG0
#
# Ep = somme 2 G mi mj ln(rij) n'est définie qu'à une constante près (dépend de l'unité de longueur) :
# on rapporte donc les écarts d'énergie à Ec(0) et non à E(0).
#
# Utilisation (depuis la racine du projet) :
#   gnuplot -e "dossier='resultats/binaire/leapfrog'" gnuplot/invariants.gp

if (!exists("dossier")) dossier = "resultats"

# Dossier des images : "resultats" remplacé par "figures" (resultats/binaire/RK4 -> figures/binaire/RK4)
if (!exists("figures")) {
    if (dossier[1:9] eq "resultats") { figures = "figures".dossier[10:*] } else { figures = "figures" }
}
system("mkdir -p ".figures)

fichier = sprintf("%s/invariants.dat", dossier)

# awk retranche les valeurs initiales (1re ligne de données) et normalise :
# colonnes produites : t  dEc/Ec0  dEp/Ec0  dE/Ec0  dLz/|Lz0|  dPx  dPy  dxG  dyG
ecarts = sprintf("< awk '!/^#/ { if (!n) { Ec0=$2; Ep0=$3; E0=$4; Px0=$5; Py0=$6; L0=$7; xG0=$8; yG0=$9; \
    aL=(L0<0?-L0:L0); if (aL==0) aL=1; n=1 } \
    print $1, ($2-Ec0)/Ec0, ($3-Ep0)/Ec0, ($4-E0)/Ec0, ($7-L0)/aL, $5-Px0, $6-Py0, $8-xG0, $9-yG0 }' %s", fichier)

set terminal pngcairo size 1400,1000 font ",11"
set output sprintf("%s/invariants.png", figures)

set multiplot layout 2,2 title sprintf("Invariants : %s", dossier) font ",14" noenhanced
set grid
set xlabel "t"
set key top left opaque box
set format y "%.1e"

set title "Échanges d'énergie (rapportés à E_c(0))"
plot ecarts using 1:2 with lines lw 2 title "ΔE_c / E_c(0)", \
     ''     using 1:3 with lines lw 2 title "ΔE_p / E_c(0)", \
     ''     using 1:4 with lines lw 2 lc rgb "black" title "ΔE / E_c(0)"

set title "Erreurs relatives sur E et L_z"
plot ecarts using 1:4 with lines lw 2 lc rgb "black" title "ΔE / E_c(0)", \
     ''     using 1:5 with lines lw 2 lc rgb "#d62728" title "ΔL_z / |L_z(0)|"

set title "Quantité de mouvement"
plot ecarts using 1:6 with lines lw 2 title "P_x - P_x(0)", \
     ''     using 1:7 with lines lw 2 title "P_y - P_y(0)"

set title "Centre de masse"
plot ecarts using 1:8 with lines lw 2 title "x_G - x_G(0)", \
     ''     using 1:9 with lines lw 2 title "y_G - y_G(0)"

unset multiplot
