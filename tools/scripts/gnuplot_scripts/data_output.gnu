reset 
set terminal postscript enhanced colour "Times-Roman, 24";
set output "C_coefficients.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "C"
set grid
set key right top
plot  [:][:] './general_log_only_data.txt' using ($1):(abs($14)) title "|iiii|"  with lines lw 1 lt 1 lc rgb "black",\
'./general_log_only_data.txt' using ($1):(abs($16)) title "|iijj|"  with lines lw 1 lt 1 lc rgb "blue",\
'./general_log_only_data.txt' using ($1):(abs(($30)-($36)))  title "|iiij|"  with lines lw 1 lt 1 lc rgb "red",\
'./general_log_only_data.txt' using ($1):(abs($22)) title "|ijji|"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):(abs($46)) title "|ikkj|"  with lines lw 1 lt 1 lc rgb "orange";


reset 
set terminal postscript enhanced colour "Times-Roman, 24";
set output "C_coefficients_log.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "C"
set grid
set key right bottom
set logscale y
plot  [:][1.0e-6:] './general_log_only_data.txt' using ($1):(abs($14)) title "|iiii|"  with lines lw 1 lt 1 lc rgb "black",\
'./general_log_only_data.txt' using ($1):(abs($16)) title  "|iijj|"  with lines lw 1 lt 1 lc rgb "blue",\
'./general_log_only_data.txt' using ($1):(abs(($30)-($36))) title "|iiij|"  with lines lw 1 lt 1 lc rgb "red",\
'./general_log_only_data.txt' using ($1):(abs($22)) title "|ijji|"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):(abs($46)) title "|ikkj|"  with lines lw 1 lt 1 lc rgb "orange";


reset 
set terminal postscript enhanced colour "Times-Roman, 14";
set output "eff_interactionQ.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "E"
set grid
set key left top
set key samplen 0.5
plot  [:][:] './general_log_only_data.txt' using ($1):(sqrt((($30)-($36))**2 + ($48)**2)) title "eff. hopping"  with lines lw 1 lt 1 lc rgb "orange",\
'./general_log_only_data.txt' using ($1):($52) title "Q-Q onsite"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):($54) title "Q-Q n-n"  with lines lw 1 lt 1 lc rgb "blue",\
'./general_log_only_data.txt' using ($1):($56) title "eff Q-Q"  with lines lw 1 lt 1 lc rgb "black";


reset 
set terminal postscript enhanced colour "Times-Roman, 14";
set output "eff_interactionQ_log.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "E"
set grid
set key left top
set key samplen 0.5
set logscale y
plot  [:][1.0e-6:] './general_log_only_data.txt' using ($1):(abs(sqrt((($30)-($36))**2 + ($48)**2))) title "eff. hopping"  with lines lw 1 lt 1 lc rgb "orange",\
'./general_log_only_data.txt' using ($1):(abs($52)) title "Q-Q onsite"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):(abs($54)) title "Q-Q n-n"  with lines lw 1 lt 1 lc rgb "blue",\
'./general_log_only_data.txt' using ($1):(abs($56)) title "eff Q-Q"  with lines lw 1 lt 1 lc rgb "black";



reset 
set terminal postscript enhanced colour "Times-Roman, 14";
set output "eff_interactionS.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "E"
set grid
set key left top
set key samplen 0.5
plot  [:][:] './general_log_only_data.txt' using ($1):($58) title "S-S intraband 2nd order"  with lines lw 1 lt 1 lc rgb "black",\
'./general_log_only_data.txt' using ($1):($60) title "S-S intraband 1st order"  with lines lw 1 lt 1 lc rgb "red",\
'./general_log_only_data.txt' using ($1):(($2)+($4)+($6)) title "S-S 2-electron interband"  with lines lw 1 lt 1 lc rgb "violet",\
'./general_log_only_data.txt' using ($1):(($8)+($10)+($12)) title "S-S 1-electron interband"  with lines lw 1 lt 1 lc rgb "brown",\
'./general_log_only_data.txt' using ($1):(($60)+($58)+($2)+($4)+($6)+($8)+($10)+($12)) title "full S-S interaction"  with lines lw 1 lt 1 lc rgb "green";




reset 
set terminal postscript enhanced colour "Times-Roman, 14";
set output "eff_interactionS1.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "E"
set grid
set key left top
set key samplen 0.5
plot  [:][:] './general_log_only_data.txt' using ($1):(($8)) title "S-S 1-electron interband F1"  with lines lw 1 lt 1 lc rgb "red",\
'./general_log_only_data.txt' using ($1):(($10)) title "S-S 1-electron interband F2"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):(($12)) title "S-S 1-electron interband F3"  with lines lw 1 lt 1 lc rgb "blue";



reset 
set terminal postscript enhanced colour "Times-Roman, 14";
set output "eff_interactionS2.eps";
#set xrange [:]
#set yrange [:]
#set xtics 5.0
#set size ratio -1
set xlabel "Alpha"
set ylabel "E"
set grid
set key left top
set key samplen 0.5
plot  [:][:] './general_log_only_data.txt' using ($1):(($2)) title "S-S 2-electron interband B1"  with lines lw 1 lt 1 lc rgb "red",\
'./general_log_only_data.txt' using ($1):(($4)) title "S-S 2-electron interband B2"  with lines lw 1 lt 1 lc rgb "green",\
'./general_log_only_data.txt' using ($1):(($6)) title "S-S 2-electron interband B3"  with lines lw 1 lt 1 lc rgb "blue";







#1alpha  

#2Re B1	 
#3Im B1	 
#4Re B2 	
#5Im B2	 
#6Re B3	 
#7Im B3			  

#8Re F1	 
#9Im F1	 
#10Re F2 	 
#11Im F2	 
#12Re F3	 
#13Im F3			 

#14- tilde C_iiii

#16- tilde C_iijj 
#18- C_spinup_iijj
#20- C_spindown_iijj

#22- tilde C_ijji
#24- C_spinup_ijji
#26- C_spindpwn_ijji

#28- tilde C_iiij
#30- C_spinup_iiij
#32- C_spindown_iiij
#34- tilde C_jjji
#36- C_spinup_jjji
#38- C_spindown_jjji

#40- tilde C_ijkk
#42- C_spinup_ijkk
#44- C_spindown_ijkk

#46- tilde C_ikkj
#48- C_spinup_ikkj
#50- C_spindown_ikkj

#52- onsite charge-charge interaction (written as n_spinup n_spindown)
#54- nn charge-charge interaction (nn interaction is written as sum over pairs of sites, thus no 1/2 in front of it)
#56- effective onsite charge-charge interaction
#58- effective frustrated spin-spin coupling
#60- effective non-frustrated XX-YY spin-spin coupling
#62- effective non-frustrated ZZ spin-spin coupling


 