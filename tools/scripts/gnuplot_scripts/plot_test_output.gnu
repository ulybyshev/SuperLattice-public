reset 
set terminal postscript enhanced colour "Times-Roman, 24";
set output "lattice_geometry2D.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
plot  [:][:] './test_output_geometry.txt' using ($6):($7):($8) notitle  with points palette  pt 7 ps 0.2;



reset 
set terminal postscript enhanced colour "Times-Roman, 24";
set output "lattice_geometry3D.eps";
set size ratio -1
set xlabel "X"
set ylabel "Y"
set zlabel "Z"
set grid
set key right top
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.2  lc rgb "red";




reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "hoppings_2D.eps";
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
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_up_down.txt' using ($1):($2):(($4)-($1)):(($5)-($2)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.0,0.45
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_up.txt' using ($1):($2):(($4)-($1)):(($5)-($2)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.45,0.0
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_down.txt' using ($1):($2):(($4)-($1)):(($5)-($2)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.45,0.45
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_down_up.txt' using ($1):($2):(($4)-($1)):(($5)-($2)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
unset multiplot



reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "hoppings_3D.eps";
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
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_up_down.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.0,0.45
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_up.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.45,0.0
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_down.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
set size 0.45, 0.45
set origin 0.45,0.45
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.2  lc rgb "green" ,\
'./test_output_hoppings_spin_down_up.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)) notitle with vectors head size 0.1,20,60 lw 0.2  lc rgb "red";
unset multiplot



