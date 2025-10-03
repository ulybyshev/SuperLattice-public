reset 
do for [i=0:2] {
set terminal postscript enhanced colour "Times-Roman, 12";
outfile=sprintf("zero_mode%d_module.eps", i)
infile_spin_up=sprintf("zero_mode%d_spin_up.txt", i)
infile_spin_down=sprintf("zero_mode%d_spin_down.txt", i)

set output outfile;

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
plot  [:][:]  infile_spin_up  using 1:2:4 notitle   with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.0,0.45
plot  [:][:]  infile_spin_down using 1:2:6  notitle   with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.45,0.0
splot  [:][:][:] infile_spin_up  using 1:2:3:4  title "spin up"  with points palette  pt 7 ps 0.3  ;
set size 0.45, 0.45
set origin 0.45,0.45
splot  [:][:][:]  infile_spin_down  using 1:2:3:6    title "spin down"  with points palette  pt 7 ps 0.3  ;
unset multiplot
}
