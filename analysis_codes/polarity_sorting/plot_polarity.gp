rese
set term svg size 600,540 font ",20"
set output 'g_barb_g_r.svg'
set ticscale 0.33
set xtics 0,2,10
set ytics 0,5,20
pl [:10][:11] 'data/average_distribution_05052023_1.0.txt' u 1:2 w l lw 2 ti 'all beads',  'data/average_distribution_05052023_1.0.txt' u 1:3 w l lw 2 ti 'barbed end'



rese
set term svg size 600,540 font ",20"
set output 'g_barb_G.svg'
set ticscale 0.33
set xtics 0,2,10
set ytics 0,5,20
pl [:10][:16] 'data/average_distribution_04012025_1.0.txt' u 1:3 w l lw 2 ti '1x','data/average_distribution_04022025_2.5.txt' u 1:3 w l lw 2 ti '2.5x', 'data/average_distribution_04032025_5.0.txt' u 1:3 w l lw 2 ti '5x','data/average_distribution_04042025_7.5.txt' u 1:3 w l lw 2 ti '7.5x'






rese
set term svg size 600,520 font ",20"
set output 'g_barb_G_inte.svg'
set ticscale 0.33
set xtics 0,5,30
set ytics 0,2,100
pl [0:27][50:55] 'data/meanpolsort_0505_0514.txt' u 2:5:6 w yerr pt 7 ps 0.75 lc 8 ti 'L=10 um'



rese
set term svg size 600,520 font ",20"
set output 'g_barb_rho_d_G_inte_10_15.svg'
set ticscale 0.33
set xtics 0,5,30
set ytics 0,1,100
pl [0:27][:3.5] 'data/meanpolsort_0505_0514.txt' u 2:($5*$7/400.0):6 w yerr pt 7 ps 0.75 lc 8 ti 'L=10 um', 'data/meanpolsort_0401_0410.txt' u 2:($5*$7/400.0):6 w yerr pt 7 ps 0.75 lc 2 ti 'L=15 um' 	#($6*$7/400.0)


rese
set term svg size 600,520 font ",20"
set output 'g_barb_rho_d_G_inte.svg'
set ticscale 0.33
set xtics 0,5,30
set ytics 0,1,100
set key off
pl [0:27][:3.5] 'data/meanpolsort_0505_0514.txt' u 2:($5*$7/400.0):6 w yerr pt 7 ps 0.75 lc 8 ti 'L=10 um'


#pl 'data/average_distribution_04012025_1.0.txt' u 1:3 w l,'data/average_distribution_04022025_2.5.txt' u 1:3 w l, 'data/average_distribution_04032025_5.0.txt' u 1:3 w l,'data/average_distribution_04042025_7.5.txt' u 1:3 w l, 'data/average_distribution_04052025_10.0.txt' u 1:3 w l, 'data/average_distribution_04062025_12.5.txt' u 1:3 w l, 'data/average_distribution_04072025_15.0.txt' u 1:3 w l, 'data/average_distribution_04082025_17.5.txt' u 1:3 w l, 'data/average_distribution_04092025_20.0.txt' u 1:3 w l, 'data/average_distribution_04102025_25.0.txt' u 1:3 w l

#pl 'data/average_distribution_04052025_10.0.txt' u 1:3 w l, 'data/average_distribution_04062025_12.5.txt' u 1:3 w l, 'data/average_distribution_04072025_15.0.txt' u 1:3 w l, 'data/average_distribution_04082025_17.5.txt' u 1:3 w l, 'data/average_distribution_04092025_20.0.txt' u 1:3 w l, 'data/average_distribution_04102025_25.0.txt' u 1:3 w l










