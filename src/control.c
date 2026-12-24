#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <ctype.h>
#ifdef MPI
#include <mpi.h>
#endif
#include "constants.h"
#include "io.h"
#include "control.h"

/* ****************************************************************************/
/*                               control file                                 */
/*                                                                            */
/* Each module reads its own keywords (init_* functions). They all open the   */
/* file with fopen_control, which removes the comments. check_control is      */
/* called once at the start : it stops on a word which is not a keyword.      */
/*                                                                            */
/* A NEW KEYWORD HAS TO BE ADDED TO THE TABLE BELOW.                          */
/* ****************************************************************************/

typedef enum { INT, REAL, WORD, PAIR, DAMP_WORD, DAMP_REAL, DAMP_INT } ValueType;
/* PAIR   : one real for each pair of types (the number is checked in read_double_types) */
/* DAMP_* : three type numbers, then one value                                           */

typedef struct {
    const char* name;
    ValueType   type;
    int         n;      /* number of values */
} Keyword;

static const Keyword keywords[] = {
    /* global.c */
    {"fposff",WORD,1}, {"ftrajff",WORD,1}, {"type_traj",WORD,1}, {"coordff",WORD,1},
    {"lverletList",WORD,1}, {"lstatic",WORD,1}, {"lreduced",WORD,1}, {"lreducedN",WORD,1},
    {"lrdf",WORD,1}, {"lmd",WORD,1}, {"lopt",WORD,1}, {"lvib",WORD,1}, {"lefg",WORD,1}, {"lvois1",WORD,1}, {"ldist",WORD,1}, {"lpstress",WORD,1},
    {"skindiff",REAL,1}, {"seed",INT,1}, {"cutshortrange",REAL,1}, {"cutlongrange",REAL,1},
    /* field.c */
    {"lcoulombic",WORD,1}, {"lnmlj",WORD,1}, {"lbmhft",WORD,1}, {"lbmhftd",WORD,1},
    {"lmorse",WORD,1}, {"massit",REAL,1},
    /* nmlj.c */
    {"qlj",PAIR,1}, {"plj",PAIR,1}, {"epslj",PAIR,1}, {"sigmalj",PAIR,1}, {"trunc",WORD,1},
    /* bmhftd.c */
    {"Abmhftd",PAIR,1}, {"Bbmhftd",PAIR,1}, {"Cbmhftd",PAIR,1}, {"Dbmhftd",PAIR,1},
    {"BDbmhftd",PAIR,1}, {"D24bmhft",PAIR,1}, {"lsmooth_bmhft",WORD,1}, {"gamma2_bmhft",REAL,1},
    /* morse.c */
    {"epsmor",PAIR,1}, {"sigmamor",PAIR,1}, {"rhomor",PAIR,1},
    /* ewald.c */
    {"lsurf",WORD,1}, {"lautoES",WORD,1}, {"alphaES",REAL,1}, {"epsw",REAL,1}, {"kES",INT,3},
    /* coulombic.c */
    {"doefg",WORD,1}, {"lefg_vasp_sign",WORD,1}, {"qit",REAL,1}, {"dipit",REAL,3},
    {"quadit",REAL,9}, {"polit",REAL,9}, {"lpoldamping",DAMP_WORD,4},
    {"pol_damp_b",DAMP_REAL,4}, {"pol_damp_c",DAMP_REAL,4}, {"pol_damp_k",DAMP_INT,4},
    {"lwfc",INT,1}, {"rcut_wfc",REAL,1}, {"ldip_wfc",WORD,1}, {"lwrite_dip_wfc",WORD,1},
    /* pim.c */
    {"omegakO",REAL,1}, {"conv_tol_ind",REAL,1}, {"extrapolate_order",INT,1},
    {"min_scf_pim_iter",INT,1}, {"max_scf_pim_iter",INT,1}, {"algo_pim",WORD,1},
    {"algo_extrapolate_dipole",WORD,1},
    /* md.c */
    {"integrator",WORD,1}, {"dt",REAL,1}, {"temp",REAL,1}, {"tauTberendsen",REAL,1},
    {"taucsvr",REAL,1}, {"annealing",REAL,1}, {"nuandersen",REAL,1}, {"tauPberendsen",REAL,1},
    {"setvel",WORD,1}, {"lmsd",WORD,1}, {"lvacf",WORD,1}, {"npropr",INT,1}, {"npropr_start",INT,1},
    {"lcsvr",WORD,1}, {"lwrite_restart",WORD,1}, {"full_restart",WORD,1},
    {"timesca_thermo",REAL,1}, {"timesca_baro",REAL,1}, {"press",REAL,1}, {"npas",INT,1},
    {"nprint",INT,1}, {"fprint",INT,1}, {"cprint",INT,1}, {"tprint",INT,1}, {"tstart",INT,1},
    {"nequil",INT,1}, {"nequilT",INT,1}, {"nequil_period",INT,1}, {"nhc_n",INT,1},
    {"nhc_mults",INT,1}, {"nhc_yosh_order",INT,1},
    /* msd.c */
    {"msdalgo",WORD,1}, {"nblcel",INT,1}, {"nblocks",INT,1}, {"tcormax",REAL,1},
    {"it0",INT,1}, {"tdifmax",REAL,1},
    /* optimisation.c */
    {"opt_optimizer",WORD,1}, {"opt_var",WORD,1}, {"opt_grad_tol",REAL,1}, {"opt_eps_tol",REAL,1},
    {"opt_nconf",INT,1}, {"opt_printflag",INT,1}, {"opt_period",INT,1}, {"opt_ncycle",INT,1},
    {"opt_traj",WORD,1},
    /* efg.c */
    {"ncefg",INT,1}, {"lefg_restart",WORD,1}, {"lefg_stat",WORD,1}, {"vzzmin",REAL,1},
    {"umin",REAL,1}, {"reseta",REAL,1}, {"resvzz",REAL,1}, {"resu",REAL,1},
    /* vois1.c */
    {"vois1algo",WORD,1}, {"cutvois1",PAIR,1}, {"nbmax",INT,1},
    /* radial_distribution.c, vib.c */
    {"nconf",INT,1}, {"dr",REAL,1}, {"vibcalc",WORD,1}, {"path",WORD,1}, {"ks",REAL,3},
    {"kf",REAL,3}, {"resdos",REAL,1}, {"omegamax",REAL,1}, {"ncell",INT,1}, {"nkphon",INT,1}, {"ngconf",INT,1}, {"tempmod",REAL,1},
    {"lwrite_vectff",WORD,1},
};

/* the control file without its comments */
static char*  control=NULL;
static size_t control_size=0;

/******************************************************************************/
static void stop(void){
#ifdef MPI
    MPI_Finalize();
#endif
    exit(1);
}

/******************************************************************************/
/* a comment starts with #, ! or // and stops at the end of the line : it is  */
/* replaced by blanks, so that the line numbers do not change                 */
static void load_control(bool ionode, char* filename){
    FILE* fp=fopenp(ionode,filename,"r");
    size_t size=0;
    size_t nmax=4096;
    int c;
    control=malloc(nmax);
    while ((c=fgetc(fp))!=EOF) {
        if (size+2>nmax) {
            nmax*=2;
            control=realloc(control,nmax);
        }
        control[size++]=c;
    }
    fclosep(ionode,fp);
    control[size++]='\n';   /* fmemopen needs at least one character */
    bool comment=false;
    for (size_t i=0;i<size;i++) {
        if (control[i]=='\n') comment=false;
        else if (control[i]=='#' || control[i]=='!') comment=true;
        else if (control[i]=='/' && control[i+1]=='/') comment=true;
        if (comment) control[i]=' ';
    }
    control_size=size;
}

/******************************************************************************/
/* open the control file without its comments, to be closed with fclosep      */
FILE* fopen_control(bool ionode, char* filename){
    if (control==NULL) load_control(ionode,filename);
    FILE* fp=fmemopen(control,control_size,"r");
    if (fp==NULL) {
        pErrorVar("opening control file %s\n",filename);
        stop();
    }
    return fp;
}

/******************************************************************************/
static const Keyword* find_keyword(const char* word){
    for (size_t i=0;i<sizeof(keywords)/sizeof(keywords[0]);i++){
        if (strcmp(word,keywords[i].name)==0) return &keywords[i];
    }
    return NULL;
}

/******************************************************************************/
/* "bmhft" keywords were spelled "bhmft" before */
static bool old_bmhft_keyword(const char* word){
    static const char* old[]={"lbhmft","lbhmftd","Abhmftd","Bbhmftd","Cbhmftd","Dbhmftd","BDbhmftd"};
    for (size_t i=0;i<sizeof(old)/sizeof(old[0]);i++){
        if (strcmp(word,old[i])==0) return true;
    }
    return false;
}

/******************************************************************************/
static bool is_real(const char* word){
    char* end;
    strtod(word,&end);
    return end!=word && *end=='\0';
}
static bool is_int(const char* word){
    char* end;
    strtol(word,&end,10);
    return end!=word && *end=='\0';
}

/******************************************************************************/
/* next word of the control file, line is the line of this word               */
static bool next_word(size_t* pos, int* line, char word[MAX_LEN+1]){
    while (*pos<control_size && isspace((unsigned char)control[*pos])) {
        if (control[*pos]=='\n') (*line)++;
        (*pos)++;
    }
    if (*pos>=control_size) return false;
    size_t n=0;
    while (*pos<control_size && !isspace((unsigned char)control[*pos])) {
        if (n<MAX_LEN) word[n++]=control[*pos];
        (*pos)++;
    }
    word[n]='\0';
    return true;
}

/******************************************************************************/
/* stop if the control file has an unknown word or a wrong value              */
void check_control(bool ionode, char* filename){
    if (control==NULL) load_control(ionode,filename);
    char word[MAX_LEN+1];
    size_t pos=0;
    int line=1;
    int nerr=0;
    bool skip=false;    /* after an unknown word : go to the next keyword */
    while (next_word(&pos,&line,word)) {
        const Keyword* key=find_keyword(word);
        if (key==NULL) {
            if (skip) continue;
            skip=true;
            nerr++;
            if (old_bmhft_keyword(word)) {
                pErrorVar("%s line %d : old keyword %s, bhmft is now spelled bmhft (Born-Mayer-Huggins-Fumi-Tosi)\n",
                          filename,line,word);
            }
            else if (is_real(word)) {
                pErrorVar("%s line %d : unexpected value %s\n",filename,line,word);
            }
            else {
                pErrorVar("%s line %d : unknown keyword %s\n",filename,line,word);
            }
            continue;
        }
        skip=false;
        for (int k=0; k<key->n || key->type==PAIR; k++) {
            size_t pos_value=pos;
            int line_value=line;
            bool found=next_word(&pos,&line,word);
            bool ok;
            switch (key->type) {
                case INT       : ok=found && is_int(word); break;
                case REAL      :
                case PAIR      : ok=found && is_real(word); break;
                case WORD      : ok=found && find_keyword(word)==NULL; break;
                case DAMP_WORD : ok=found && ( k<3 ? is_int(word) : find_keyword(word)==NULL ); break;
                case DAMP_REAL : ok=found && ( k<3 ? is_int(word) : is_real(word) ); break;
                default        : ok=found && is_int(word); break;
            }
            if (ok) continue;
            /* this word is not a value of key : it is read again as a keyword */
            pos=pos_value;
            line=line_value;
            if (key->type==PAIR && k>0) break;
            nerr++;
            pErrorVar("%s line %d : wrong or missing value for %s\n",filename,line_value,key->name);
            /* a wrong value is skipped, to go on with the next keyword */
            if (found && find_keyword(word)==NULL) next_word(&pos,&line,word);
            break;
        }
    }
    if (nerr>0) stop();
}

/******************************************************************************/
/* the types of lpoldamping, pol_damp_* are numbered from 0 to ntype-1        */
void check_type_index(bool ionode, size_t type, size_t it, size_t jt, size_t ntype, const char* strvar){
    if (type<ntype && it<ntype && jt<ntype) return;
    pErrorVar("%s %zu %zu %zu : the types are numbered from 0 to %zu\n",strvar,type,it,jt,ntype-1);
    stop();
}
