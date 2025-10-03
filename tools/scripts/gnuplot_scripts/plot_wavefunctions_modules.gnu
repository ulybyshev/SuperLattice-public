reset 
do for [i=1:18] {
set terminal postscript enhanced colour "Times-Roman, 12";
outfile=sprintf("wavefunction_module%d.eps", i)
set output outfile;
col1=4*i;
col2=4*i+1;
col3=4*i+2;
col4=4*i+3;

#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
set multiplot layout 2,2 columnsfirst 
set size 0.45, 0.45
set origin 0.0,0.0
plot  [:][:] './wavefunctions.txt' using 1:2:col1 notitle   with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.0,0.45
plot  [:][:] './wavefunctions.txt' using 1:2:col3  notitle   with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.45,0.0
splot  [:][:][:] './wavefunctions.txt' using 1:2:3:col1  title "spin up"  with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.45,0.45
splot  [:][:][:] './wavefunctions.txt' using 1:2:3:col3    title "spin down"  with points palette  pt 7 ps 0.3  ;
unset multiplot
}
