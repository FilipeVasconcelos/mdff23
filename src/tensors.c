#include <stdio.h>
#include "constants.h"
#include "tensors.h"
void print_tensorRK2(TENSOR_RK2 tens){
    for (int i=0;i<3;i++){
        for (int j=0;j<3;j++){
            printf(FORMAT_ee(1),tens.ab[i][j]);
        }
        putchar('\n');
    }
    putchar('\n');
}
