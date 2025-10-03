reset 
set terminal pdfcairo  enhanced color  font "Times-Roman, 12";
set output "averaged_spectral_functions.pdf";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "omega"
set ylabel "rho"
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


plot  [0.0:4.0][:] './averaged_analytical_cont_spectral_func_T2.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T2" ls 1,\
'./averaged_analytical_cont_spectral_func_T3.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T3" ls 2,\
'./averaged_analytical_cont_spectral_func_T4.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T4" ls 3,\
'./averaged_analytical_cont_spectral_func_T5.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T5" ls 4,\
'./averaged_analytical_cont_spectral_func_T6.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T6" ls 5,\
'./averaged_analytical_cont_spectral_func_T7.txt' using ($1):($2):(($2)-($4)):(($2)+($5))  with yerrorbars  title "T7" ls 6;
