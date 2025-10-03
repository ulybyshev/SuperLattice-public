reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "potentials_2D.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
set cbrange [0.0:1.0]
set palette model CMY rgbformulae 7,5,15
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.4  lc rgb "green" ,\
'./test_output_centered_potentials.txt' using ($1):($2):(($4)-($1)):(($5)-($2)):(($7)) notitle with vectors head size 0.1,20,60 lw 1.0  linecolor palette z;



reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "potentials_3D.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
set cbrange [0.0:1.0]
set palette model CMY rgbformulae 7,5,15
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.4  lc rgb "green" ,\
'./test_output_centered_potentials.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)):(($7)) notitle with vectors head size 0.03,20,60 lw 1.0  linecolor palette z;


reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "potentials_2D_all.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
set cbrange [0.0:1.0]
set palette model CMY rgbformulae 7,5,15
plot  [:][:] './test_output_geometry.txt' using ($6):($7)  notitle pt 7 ps 0.4  lc rgb "green" ,\
'./test_output_all_potentials.txt' using ($1):($2):(($4)-($1)):(($5)-($2)):(($7)) notitle with vectors head size 0.1,20,60 lw 1.0  linecolor palette z;



reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "potentials_3D_all.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set size ratio -1
set xlabel "X"
set ylabel "Y"
set grid
set key right top
set cbrange [0.0:1.0]
set palette model CMY rgbformulae 7,5,15
splot  [:][:][:] './test_output_geometry.txt' using ($6):($7):($8)  notitle pt 7 ps 0.4  lc rgb "green" ,\
'./test_output_all_potentials.txt' using ($1):($2):($3):(($4)-($1)):(($5)-($2)):(($6)-($3)):(($7)) notitle with vectors head size 0.03,20,60 lw 1.0  linecolor palette z;


