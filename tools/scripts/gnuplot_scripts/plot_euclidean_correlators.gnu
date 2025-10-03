reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "1el_0_0_diag.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_1el.txt' every ::9::136   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_1el.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_1el.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_1el.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;

#to combine two files together
#'< paste  ./C1_D_combined/qmc_running_averages35_1el.txt   ./D_C1_combined/qmc_running_averages35_1el.txt '     every ::9::136  using ($1):(0.5*(($6)+($15))):(($7)/sqrt(2.0))   with errorbars  title "D+C1, C1+D averaged" ls 5;




reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "1el_0_0_non_diag.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_1el.txt' every ::137::264   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_1el.txt'   every ::137::264   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_1el.txt'   every ::137::264   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_1el.txt'   every ::137::264   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;






reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "2el_reg0_0_0.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_2el_reg0.txt' every ::9::136   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_2el_reg0.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_2el_reg0.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_2el_reg0.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;




reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "2el_reg0_0_1.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_2el_reg0.txt' every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_2el_reg0.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_2el_reg0.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_2el_reg0.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;





reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "2el_reg1_0_1.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_2el_reg1.txt' every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_2el_reg1.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_2el_reg1.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_2el_reg1.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;






reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "2el_reg2_0_0.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_2el_reg2.txt' every ::9::136   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_2el_reg2.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_2el_reg2.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_2el_reg2.txt'   every ::9::136   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;




reset 
set terminal postscript enhanced colour "Times-Roman, 12";
set output "2el_reg2_0_1.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
set xlabel "t"
set ylabel "G"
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
plot  [0.1:127.1][:] './C2_only/QMC_data_output_2el_reg2.txt' every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C2" ls 1,\
 './D_C2_combined/QMC_data_output_2el_reg2.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C2" ls 2,\
'./D_C1_combined/qmc_running_averages35_2el_reg2.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "D+C1" ls 3,\
'./C1_D_combined/qmc_running_averages35_2el_reg2.txt'   every ::2059::2186   using ($1):($6):($7)  with errorbars  title "C1+D" ls 4;


