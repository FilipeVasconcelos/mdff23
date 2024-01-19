#!/bin/bash

EXECP2K=cp2k
EXEMDFF23=/home/filipe/dev/mdff23/src/mdff23.x
EXEMDFF=/home/filipe/dev/mdff/src/mdff.x

cp2k=true
mdff=true

if $cp2k
then
	echo "running CP2K test (ex12)"
	rm -rf cp2k
	mkdir -p cp2k
	cd cp2k
	cp ../config/mdff/control_gr.F .
	cp ../config/cp2k/input_pim.cp2k .
	cp ../config/cp2k/*.POT .
	$EXECP2K -i input_pim.cp2k -o output_pim.cp2k
	mv SiO2-1.cell SiO2-pos-1.cell
	xyztoff -i SiO2-pos-1.xyz -o TRAJFF
	mpirun -np 2 $EXEMDFF control_gr.F > stdout_gr
	cd ..
fi

if $mdff
then
	echo "running mdff test (ex12)"
	rm -rf mdff 
	mkdir -p mdff
	cd mdff
	cp ../config/mdff/control_* .
	cp ../config/mdff/POSFF .
	$EXEMDFF23 control_md.s > log.md 
	$EXEMDFF control_gr.F > log.gr
	cd ..
fi


cat > plot.gr << eof
#!/usr/bin/gnuplot -persist
set multiplot layout 2,2 title "EX12 : Radial Distribution"
set title "ALL-ALL"
p 'cp2k/GRTFF' u 1:2 w l title "CP2K",'mdff/GRTFF' u 1:2 w l title "MDFF23"
set title "O-O"
p 'cp2k/GRTFF' u 1:3 w l title "CP2K",'mdff/GRTFF' u 1:3 w l title "MDFF23"
set title "O-Si"
p 'cp2k/GRTFF' u 1:4 w l title "CP2K",'mdff/GRTFF' u 1:4 w l title "MDFF23"
set title "Si-Si"
p 'cp2k/GRTFF' u 1:5 w l title "CP2K",'mdff/GRTFF' u 1:5 w l title "MDFF23"
eof
chmod u+x plot.gr
./plot.gr

