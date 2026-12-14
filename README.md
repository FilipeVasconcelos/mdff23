# mdff23

## Compilation

Dépendances (Ubuntu/Debian) :

    sudo apt install libopenblas-dev liblapacke-dev liblbfgs-dev
    sudo apt install libopenmpi-dev openmpi-bin   # optionnel, pour MPI
    sudo apt install libomp-dev                   # seulement pour clang

Puis, dans `src/` :

    make                 # gcc + OpenMP (défaut)
    make CC=clang        # clang (LLVM OpenMP)
    make CC=mpicc        # MPI + OpenMP (toute commande CC contenant "mpi" active -DMPI)
    make CC=mpiicx       # Intel oneAPI (icx + Intel MPI)

Changer de compilateur relance automatiquement une compilation complète
(les objets de compilateurs différents ne se lient pas entre eux).

## Graine du générateur aléatoire (`seed`)

Les vitesses initiales (et le thermostat CSVR) utilisent `rand()`. Le mot-clé
`seed` du fichier de contrôle fixe la graine :

    seed  12345

- présent : la graine est cette valeur, les runs sont reproductibles (même
  résultat quel que soit le nombre de processus MPI) ;
- absent : la graine est tirée de l'horloge et change à chaque lancement.

La graine utilisée est affichée en début de sortie. Avec la même graine, mdff23
et mdff (Fortran) ne donnent pas les mêmes vitesses : les générateurs diffèrent.
En `full_restart`, les vitesses sont relues du fichier RESTART.
