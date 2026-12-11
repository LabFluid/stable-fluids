GCC_COMMAND="gcc solver.c demo.c -fopenmp -lGL -lGLU -lglut -O3 -lm -march=native -flto -lm -Wall -ggdb "

if [ -z "$1" ]; then
	$GCC_COMMAND -o demo -DFIN &
	$GCC_COMMAND -o demo_mag -DFIN -DMAG
	wait
elif [ "$1" = "-i" ]; then
	$GCC_COMMAND -o demo  &
	$GCC_COMMAND -o demo_mag -DMAG
	wait
elif [ "$1" = "-r" ]; then
	$GCC_COMMAND -o demo -DFIN &
	$GCC_COMMAND -o demo_mag -DFIN -DMAG
	wait
	./demo &
	./demo_mag
	wait
	gnuplot -p -e 'set multiplot layout 2,1 title "Conservação na Simulação";
		set xlabel "Tempo (num. de passos)";
		set logscale y;
		set format y "10^{%L}";
		set ylabel "Energia Cinética";
		plot "plot.txt" using 1:2 with linespoints title "Energia", "plot_mag.txt" using 1:2 with linespoints title "Energia com magnitude preservada";
		unset logscale y;
		set format y "%g";
		set ylabel "Massa";
		set key bottom;
		plot "plot.txt" using 1:3 with linespoints title "Massa", "plot_mag.txt" using 1:3 with linespoints title "Massa com magnitude preservada";
		unset multiplot'
elif [ "$1" = "-p" ]; then
	gnuplot -p -e 'set multiplot layout 2,1 title "Conservação na Simulação";
		set xlabel "Tempo (num. de passos)";
		set logscale y;
		set format y "10^{%L}";
		set ylabel "Energia Cinética";
		plot "plot.txt" using 1:2 with linespoints title "Energia", "plot_mag.txt" using 1:2 with linespoints title "Energia com magnitude preservada";
		unset logscale y;
		set format y "%g";
		set ylabel "Massa";
		set key bottom;
		plot "plot.txt" using 1:3 with linespoints title "Massa", "plot_mag.txt" using 1:3 with linespoints title "Massa com magnitude preservada";
		unset multiplot'
fi
