reset 
set terminal pdfcairo  enhanced color  font "Times-Roman, 12";
set output "actions.pdf";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "ln action"
set ylabel "T index"
set grid
set key right top


set pointintervalbox 0
set style fill solid 1.0 noborder    # Remove borders around filled points
set style line 1 lt 1 lc rgb "black" pt 7 ps 0.25
set style line 2 lt 1 lc rgb "blue" pt 7 ps 0.25
set style line 3 lt 1 lc rgb "green" pt 7 ps 0.25
set style line 4 lt 1 lc rgb "red" pt 7 ps 0.25
set style line 5 lt 1 lc rgb "violet" pt 7 ps 0.25
set style line 6 lt 1 lc rgb "orange" pt 7 ps 0.25


plot  [:][:] './final_actions.txt' using ($1):($5):(($5)-($6)):(($5)+($6))  with yerrorbars  notitle "" ls 1;



reset 
set terminal pdfcairo  enhanced color  font "Times-Roman, 12";
set output "actions_2nd_der.pdf";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "ln action 2nd der"
set ylabel "T index"
set grid
set key right top


set pointintervalbox 0
set style fill solid 1.0 noborder    # Remove borders around filled points
set style line 1 lt 1 lc rgb "black" pt 7 ps 0.25
set style line 2 lt 1 lc rgb "blue" pt 7 ps 0.25
set style line 3 lt 1 lc rgb "green" pt 7 ps 0.25
set style line 4 lt 1 lc rgb "red" pt 7 ps 0.25
set style line 5 lt 1 lc rgb "violet" pt 7 ps 0.25
set style line 6 lt 1 lc rgb "orange" pt 7 ps 0.25


plot  [:][:] './final_actions_2nd_derivative.txt' using ($1):($2):(($2)-($3)):(($2)+($3))  with yerrorbars  notitle "" ls 1;



