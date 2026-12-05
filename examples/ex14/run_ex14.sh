#!/bin/bash
# Example 14 : full run compared to split run 1 + split run 2 (RESTART)
EXEMDFF=mdff23.x
rm -rf mdff23
mkdir -p mdff23
cd mdff23
cp ../config/control_* .
for sys in lj pim pim_nvt
do
    if [ ${sys} == "lj" ]; then cp ../config/POSFF.Ar POSFF; else cp ../config/POSFF.SiO2 POSFF; fi
    for run in full_run splited_run1 splited_run2
    do
        echo "${sys} : ${run}"
        $EXEMDFF control_md_${run}_${sys}.s > stdout_md_${run}_${sys}
        mv OSZIFF OSZIFF.${run}_${sys}
    done
    # total energy : full run against the second part of the split run (same step numbers)
    grep -E '^ +[0-9]+ +[0-9.]+e[-+][0-9]+ ' OSZIFF.full_run_${sys}     | awk 'NR%2==1{print $1,$3}' \
          > etot.full_run_${sys}
    grep -E '^ +[0-9]+ +[0-9.]+e[-+][0-9]+ ' OSZIFF.splited_run2_${sys} | awk 'NR%2==1{print $1,$3}' > etot.splited_run2_${sys}
done
cd ..

cat > plot.ex14 << eof
reset
set xlabel "# step"
set ylabel "E_tot (eV)"
p 'mdff23/etot.full_run_lj' w l lc 3 title "LJ FULL run",'mdff23/etot.splited_run2_lj' w p lc 2 title "LJ RUN 2"
pause -1
p 'mdff23/etot.full_run_pim' w l lc 3 title "PIM FULL run",'mdff23/etot.splited_run2_pim' w p lc 2 title "PIM RUN 2"
pause -1
p 'mdff23/etot.full_run_pim_nvt' w l lc 3 title "PIM NVT FULL run",'mdff23/etot.splited_run2_pim_nvt' w p lc 2 title "PIM NVT RUN 2"
pause -1
eof
gnuplot plot.ex14
