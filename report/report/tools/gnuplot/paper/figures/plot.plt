# figure properties
set size 1,1
set notitle 
set border
set grid
set notime
 
# the output driver is epslatex with fontsize 8
# (use \fontsize{8}{10}\seletfont in figure environment)
set terminal epslatex color 8 size 12cm,6cm
 
# axis properties
set noautoscale xy
set xrange [0:12]
set yrange [-1:1]
set yzeroaxis
set xzeroaxis
set xtics 1
set ytics 0.2
set zero 1e-08
set xlabel "$t$ [s]"
set ylabel "State vector ${\\boldmath x}$" offset 1,0
 
# legend
set key notitle top right Left reverse opaque box height 1 spacing 1.2
 
 
# get the contents of env-variable "figure"
frequency = system("echo $frequency");
 
# the files (relative to the mein tex-file!) depending on frequency
data="figures/plot_".frequency.".dat"
figure="figures/plot_".frequency.".tex"
set output figure
 
# do the plotting
plot  data  using  1:2 title "$x_1 = \\sin(".frequency."t)$" with lines lw 3 lt 1 lc rgb "#4444CC", \
      data  using  1:3 title "$x_2 = \\cos(".frequency."t)$" with lines lw 3 lt 2 lc rgb "#CC4444";
 
# close the output file by setting a new empty output
set output