set term cairolatex pdf size 8cm,8cm color colortext font ",11"

set decimalsign "." # für den input
#               Style
# !!!___________________________ !!!
set grid xtics
set grid ytics
# set grid mxtics
# set grid mytics
set style line 80 linetype 1 linecolor rgb "#888888"
set style line 81 linetype 1 linecolor rgb "#808080" linewidth 0.5
set border back linestyle 80
set grid back linestyle 81
set xtics textcolor rgb "#000000"
set ytics textcolor rgb "#000000"
set y2tics textcolor rgb "#000000"

set xlabel "x"
set ylabel "p(x)"

set xrange [-4:4]
set yrange [*:*]

set logscale y

set nokey

set term cairolatex pdf size 9cm,8cm color colortext font ",11"
set output "Figures/Comparison_Walk_Limiting.tex"

set title "Comparison of the walks and limiting distributions, quantum and classical"
plot "Tabs/Comparison.dat" using 1:2 with lines lw 2 lc rgb "#558833",\
"Tabs/Comparison.dat" using 1:3 with lines lw 2 lc rgb "#558833",\
"Tabs/Comparison.dat" using 1:4 with lines lw 2 lc rgb "#558833",\
"Tabs/Comparison.dat" using 1:5 with lines lw 2 lc rgb "#333388",\
"Tabs/Comparison.dat" using 1:6 with lines lw 2 lc rgb "#333388",\
"Tabs/Comparison_Q.dat" using 1:2 with lines lw 2 lc rgb "#558833",\
"Tabs/Comparison_C.dat" using 1:2 with lines lw 2 lc rgb "#333388",\
