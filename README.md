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
