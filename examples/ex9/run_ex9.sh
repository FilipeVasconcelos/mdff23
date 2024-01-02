#!/bin/bash

pwds=$PWD
EXEMDFF=/home/filipe/dev/mdff23/src/mdff23.x
EXECP2K=cp2k

echo "generate control files"
./config/gen_tests test.config
ntest=`wc -l config/DOALLC | awk '{print $1}'`
echo "number of tests : ${ntest}"

for ((k=1;k<=$ntest;k++))
do
	rep=test.$k
	echo " doing $rep ..."
	# ----------------------------------------
	echo " cp2k running"
	if [ -d cp2k/$rep ]; then
		echo " cp2k/$rep already exists... cleaning"
		rm cp2k/$rep/*
	else
		mkdir -p cp2k/$rep
	fi
	cd cp2k/$rep
	cp $pwds/config/run_cp2k run
	cp $pwds/config/pot_cp2k/*CP2K.POT .
	cp $pwds/config/pot_cp2k/input_$rep.cp2k input.cp2k
	./run $EXECP2K
	cd $pwds
	# ----------------------------------------
	echo " mdff running"
	if [ -d mdff/$rep ]; then
		echo " mdff/$rep already exists... cleaning"
		rm mdff/$rep/*
	else
		mkdir -p mdff/$rep
	fi
	cd mdff/$rep
	cp $pwds/config/POSFF .
	cp $pwds/config/run_mdff run
	cp $pwds/config/pot_mdff/control_$rep.s control.s
	./run $EXEMDFF $rep
	cd $pwds
	# ----------------------------------------
    ./config/compare ${rep} 

done
