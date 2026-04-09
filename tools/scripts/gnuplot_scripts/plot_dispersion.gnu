reset
set terminal pdf  enhanced colour font "Times-Roman, 20";
set output "dispersion_lower.pdf";
set xlabel "k_x" font ",22";
set ylabel "k_y"  font ",22";
set cbrange [-5.5:-4.5]
set cbtics 0.25
set palette defined (-5.5  "blue",     -5.25  "green",    -5.00  "orange",  -4.75 "red",  -4.5 "violet")
set colorbox  default
unset key
set size ratio -1
plot  [:][:]  "dispersion_high_res.txt" using ($3):($4):($20)  with points palette ps 0.4 pt 5,\
"dispersion_lattice_points.txt" using ($3):($4)  with points pt 7  ps 0.1 lc rgb "black";


reset
set terminal pdf  enhanced colour font "Times-Roman, 20";
set output "dispersion_zero.pdf";
set xlabel "k_x" font ",22";
set ylabel "k_y"  font ",22";
set cbrange [-4.0:-3.6]
set cbtics 4.0
set palette defined (-4.0  "blue",     -3.9 "green",    -3.8  "orange",  -3.7 "red",  -3.6 "violet")
set colorbox  default
unset key
set size ratio -1
plot  [:][:]  "dispersion_high_res.txt" using ($3):($4):($21)  with points palette ps 0.4 pt 5,\
"dispersion_lattice_points.txt" using ($3):($4)  with points pt 7  ps 0.1 lc rgb "black";



reset
set terminal pdf  enhanced colour font "Times-Roman, 20";
set output "dispersion_upper.pdf";
set xlabel "k_x" font ",22";
set ylabel "k_y"  font ",22";
set cbrange [0.0:0.4]
set cbtics 4.0
set palette defined (0.0  "blue",     0.1 "green",    0.2  "orange",  0.3 "red",  0.4 "violet")
set colorbox  default
unset key
set size ratio -1
plot  [:][:]  "dispersion_high_res.txt" using ($3):($4):($23)  with points palette ps 0.4 pt 5,\
"dispersion_lattice_points.txt" using ($3):($4)  with points pt 7  ps 0.1 lc rgb "black";





#reset
#set terminal pdf  enhanced colour font "Times-Roman, 20";
#set output "dispersion_Gamma_M_K.pdf";
#set xlabel "k" font ",22";
#set ylabel "E"  font ",22";
#set key
#plot  [:][:]  "dispersion_Gamma_M_K.txt" using (($1)+($2)):($20) with lines title "lower" lw 1 lc rgb "red",\
#"dispersion_Gamma_M_K.txt" using (($1)+($2)):($21) with lines title "zero" lw 1 lc rgb "green",\
#"dispersion_Gamma_M_K.txt" using (($1)+($2)):($23) with lines title "upper" lw 1 lc rgb "blue";


reset 
set terminal postscript enhanced colour "Times-Roman, 32";
n=100 #number of intervals
max=10.0 #max value
min=-10.0 #min value
width=(max-min)/n #interval width
#function used to map a value to the intervals
hist(x,width)=width*floor(x/width)+width/2.0
set terminal pdf  enhanced colour font "Times-Roman, 20";
set output "DoS.pdf";
set xrange [min:max]
#set yrange [0:0.3]
set xtics min,(max-min)/5,max
set boxwidth width*0.9
set style fill solid 0.5 #fillstyle
set tics out nomirror
set xtics 1.0
set xlabel "E"
set ylabel "DoS"
set grid
#count and plot
plot  'spectrum.txt' u (hist($1,width)):(1.0/9220) smooth freq  w boxes lc rgb "red" notitle
