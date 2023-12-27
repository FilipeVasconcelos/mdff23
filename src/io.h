#ifndef IO_H
#define IO_H
#define SEPARATOR  if (ionode) for(int i=0;i<61;i++)  putchar('=');putchar('\n') 
#define LSEPARATOR for(int i=0;i<61;i++)  putchar('-');putchar('\n')
#define BSEPARATOR for(int i=0;i<105;i++) putchar('-');putchar('\n')
#define BLANKLINE  putchar('\n');
#define BSEPF(X) for(int i=0;i<105;i++) fprintf(X,"-");fprintf(X,"\n")
#define io_node if ( ionode )
#define io_pnode if ( ionode && iopnode(istep,npas,nprint) )
#define pError(X) if (ionode) fprintf(stderr,RED"ERROR : "RES X)

bool get_ionode(int myrank);
int iopnode(int step,int npas, int nprint);
int iopsnode(int step,int npas, int nprint,int start);
#endif
