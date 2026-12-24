#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "constants.h"
#include "io.h"
#include "control.h"
#include "field.h"
#include "config.h"
#include "kspace.h"
#include "coulombic.h"
#include "tt_damp.h"

#ifdef DEBUG
    #define DEBUG_COUL
    #define DEBUG_DIPOLE
#endif
//#define DEBUG_
#ifdef DEBUG_
    #define DEBUG_COUL
    #define DEBUG_DIPOLE
#endif

void updateCoulInfo(CoulInfo* coul,bool lqch, bool ldip, bool ldmp, bool lqua, bool lpim)
{
    coul->lqch=lqch;
    coul->ldip=ldip;
    coul->ldmp=ldmp;
    coul->lqua=lqua;
    coul->lpim=lpim;
}

void copyCoulInfo(CoulInfo source, CoulInfo* destination)
{
    destination->lqch=source.lqch;
    destination->ldip=source.ldip;
    destination->ldmp=source.ldmp;
    destination->lqua=source.lqua;
    destination->lpim=source.lpim;
    destination->doefg=source.doefg;
    destination->lefg_vasp_sign=source.lefg_vasp_sign;
}


/******************************************************************************/
void init_coulombic(bool ionode, char* filename, Global* simu, Cell* simuCell, IonType* types, CoulInfo* coul){

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    size_t it,jt,type;
    size_t kchg=0;
    size_t kdip=0;
    size_t kqua=0;
    size_t kpol=0;
    size_t kwfc=0;

    for(size_t it=0;it<simu->ntype;it++){
        types[it].qit=0.0;
        types[it].lwfc=0;
        for (size_t i=0;i<3;i++) {
            types[it].dipit[i]=0.0;
            types[it].lpolar=false;
            for (size_t j=0;j<3;j++) {
                types[it].quadit[i][j]=0.0;
                types[it].polit[i][j]=0.0;
            }
        }
        for(size_t jt=0;jt<simu->ntype;jt++){
            for(size_t kt=0;kt<simu->ntype;kt++){
                types[it].lpoldamping[jt][kt]=false;
                types[it].pol_damp_b[jt][kt]=0.0;
                types[it].pol_damp_c[jt][kt]=0.0;
                types[it].pol_damp_k[jt][kt]=0;
            }
        }
    }


    coul->doefg=false;
    coul->lefg_vasp_sign=false;
    coul->ldip_wfc=true;
    coul->lwrite_dip_wfc=false;
    coul->rcut_wfc=0.71;
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_bool(ionode,fp,buffer,"doefg",&coul->doefg);
        read_bool(ionode,fp,buffer,"ldip_wfc",&coul->ldip_wfc);
        read_bool(ionode,fp,buffer,"lwrite_dip_wfc",&coul->lwrite_dip_wfc);
        read_double(ionode,fp,buffer,"rcut_wfc",&coul->rcut_wfc);
        // Wannier centres on type (one line per type, as qit)
        if (strcmp(buffer,"lwfc") == 0 ) {
            check_nlines(ionode,kwfc,simu->ntype,"lwfc");
            check_fscanf_fp_dd_var(&types[kwfc].lwfc,"reading lwfc of type [%zu] in control file\n",kwfc);
            kwfc+=1;
        }
        read_bool(ionode,fp,buffer,"lefg_vasp_sign",&coul->lefg_vasp_sign);
        read_double_index(ionode,fp,buffer,&kchg,simu->ntype,"qit",&types[kchg].qit);
        // dipole on type
        if (strcmp(buffer,"dipit") == 0 ) {
            check_nlines(ionode,kdip,simu->ntype,"dipit");
            for (size_t i=0;i<3;i++) {
                check_fscanf_fp_lf_var(&types[kdip].dipit[i],
                         "reading %s component of dipit of type [%zu] in control file\n",component(i),kdip);
            }
            kdip+=1;
        }
        // quadrupole on type
        if (strcmp(buffer,"quadit") == 0 ) {
            check_nlines(ionode,kqua,simu->ntype,"quadit");
            for (size_t i=0;i<3;i++) {
                for (size_t j=0;j<3;j++) {
                check_fscanf_fp_lf_var(&types[kqua].quadit[i][j],
                         "reading %s%s component of dipit of type [%zu] in control file\n",component(i),component(j),kqua);
                }
            }
            kqua+=1;
        }
         // poldip tensor on type
        if (strcmp(buffer,"polit") == 0 ) {
            check_nlines(ionode,kpol,simu->ntype,"polit");
            for(int i=0;i<3;i++){
                for(int j=0;j<3;j++){
                    check_fscanf_fp_lf_var(&types[kpol].polit[i][j],
                         "reading %s%s component of polit of type [%zu] in control file\n",component(i),component(j),kpol);
                    if (types[kpol].polit[i][j] != 0.0) types[kpol].lpolar=true;
                }
            }
            kpol+=1;
        }
        // pola on type
        if (strcmp(buffer,"lpoldamping") == 0 ) {
            check_fscanf_fp_zu(&type,"reading type of lpoldamping\n");
            check_fscanf_fp_zu(&it,"reading component 1 of lpoldamping\n");
            check_fscanf_fp_zu(&jt,"reading component 2 of lpoldamping\n");
            check_type_index(ionode,type,it,jt,simu->ntype,"lpoldamping");
            check_fscanf_fp_ss(buffer,"reading value of lpoldamping\n");

            types[type].lpoldamping[it][jt]=check_boolstring(ionode,"lpoldamping",buffer);
        }
        if (strcmp(buffer,"pol_damp_b") == 0 ) {
            check_fscanf_fp_zu(&type,"reading type of pol_damp_b\n");
            check_fscanf_fp_zu(&it,"reading component 1 of pol_damp_b\n");
            check_fscanf_fp_zu(&jt,"reading component 2 of pol_damp_b\n");
            check_type_index(ionode,type,it,jt,simu->ntype,"pol_damp_b");
            check_fscanf_fp_lf_var(&types[type].pol_damp_b[it][jt],
                                   "reading pol_damp_k for type [%zu] and components %zu %zu\n",type,it,jt);
        }
        if (strcmp(buffer,"pol_damp_c") == 0 ) {
            check_fscanf_fp_zu(&type,"reading type of pol_damp_c\n");
            check_fscanf_fp_zu(&it,"reading component 1 of pol_damp_c\n");
            check_fscanf_fp_zu(&jt,"reading component 2 of pol_damp_c\n");
            check_type_index(ionode,type,it,jt,simu->ntype,"pol_damp_c");
            check_fscanf_fp_lf_var(&types[type].pol_damp_c[it][jt],
                                   "reading pol_damp_k for type [%zu] and components %zu %zu\n",type,it,jt);
        }
        if (strcmp(buffer,"pol_damp_k") == 0 ) {
            check_fscanf_fp_zu(&type,"reading type of pol_damp_k\n");
            check_fscanf_fp_zu(&it,"reading component 1 of pol_damp_k\n");
            check_fscanf_fp_zu(&jt,"reading component 2 of pol_damp_k\n");
            check_type_index(ionode,type,it,jt,simu->ntype,"pol_damp_k");
            check_fscanf_fp_dd_var(&types[type].pol_damp_k[it][jt],
                                   "reading pol_damp_k for type [%zu] and components %zu %zu\n",type,it,jt);
        }
    }
    fclosep(ionode,fp);

    coul->lqch = false; coul->ldip= false; coul->lqua = false; coul->lpim=false; coul->ldmp = false;
    coul->lwannier = false;
    for(int it=0; it< simu->ntype ; it++){
        if (types[it].lwfc > 0) coul->lwannier = true;
        if (types[it].qit != 0.0 ) coul->lqch = true;
        for (int j=0;j<3;j++){
            if ( types[it].dipit[j] != 0.0 ) coul->ldip = true;
            for(int k=0;k<3;k++){
                if (types[it].quadit[j][k] != 0.0 ) coul->lqua = true;
                if (types[it].polit[j][k] != 0.0 )  {
                    coul->lpim = true;
                    coul->ldip = true;
                }
            }
        }
    }
    for (int it =0; it<simu->ntype; it++){
            for (int kt =0; kt<simu->ntype; kt++){
                if(types[it].lpoldamping[it][kt]) coul->ldmp=true;
                types[it].lpoldamping[kt][it] = types[it].lpoldamping[it][kt];
                types[it].pol_damp_b[kt][it] = types[it].pol_damp_b[it][kt];
                types[it].pol_damp_c[kt][it] = types[it].pol_damp_c[it][kt];
                types[it].pol_damp_k[kt][it] = types[it].pol_damp_k[it][kt];
            }
    }

    if (coul->ldmp)  get_TT_damp();
    /* dipoles of the Wannier centres (computed in engforce, as mdff moment_from_WFc) */
    if ( coul->lwannier && coul->ldip_wfc ) coul->ldip = true;

    if (  ! ( ( coul->lqch)  || ( coul->ldip ) || ( coul->lqua ) ) ) {
        pError("with lcoulombic :  charges, dipoles or quadrupoles need to be set\n");
        exit(-1);
    }

    info_coulombic(ionode, simu, types, coul);
}
/******************************************************************************/
void info_coulombic(bool ionode, Global* simu, IonType* types, CoulInfo* coul){
    double qtot=0.0;
    double qtot2=0.0;
    double qit;
    for (size_t it=0;it<simu->ntype;it++){
        qit=types[it].qit*types[it].nionit;
        qtot+=qit;
        qtot2+=qit*qit;    
    }
    if (ionode) {
        printlabel(true, "Coulombic potential");
        if ( (coul->ldip) || (coul->lqch) ) {
            printf("total charge q   : %lf\n",qtot);
            printf("total charge q^2 : %lf\n",qtot2);
            if (coul->lqch) {
                printf("charge-charge interaction : \n");
                putchar('\n');
                printf("        qi qj   \n");
                printf(" Vij = -------  \n");
                printf("         rij    \n");
                putchar('\n');
            }
            if (coul->ldip) {
                printf("dipole-dipole interaction : \n");
                putchar('\n');
                printf("                /                  -->  -->     -->   -->   \\\n");
                printf("           1    | -->   -->      ( mui .rij ) ( rij . muj )  |\n");
                printf(" Vij =  ------- | mui . muj - 3 ---------------------------  |\n");
                printf("         rij^3  \\                            rij^2          /\n");
                putchar('\n');
            }
            if ( (coul->ldip) && (coul->lqch) ) {
                printf("charge-dipole interaction : \n");
                putchar('\n');
                printf("             -->   -->   \n");
                printf("          qi muj . rij   \n");
                printf(" Vij =  ---------------- \n");
                printf("             rij^3       \n");
                putchar('\n');
            }
            if ( coul->lwannier ) {
                printf("dipoles from Wannier centres (radius rcut_wfc = %.4f A) : %s\n",coul->rcut_wfc,
                       coul->ldip_wfc ? "added to the dipoles" : "computed only (ldip_wfc false)");
                for (size_t it=0;it<simu->ntype;it++){
                    if (types[it].lwfc > 0) printf("  %d centres per ion of type %s\n",types[it].lwfc,types[it].atypit);
                    if (types[it].lwfc < 0) printf("  type %s : Wannier centres\n",types[it].atypit);
                }
                putchar('\n');
            }
            if ( coul->lpim) {
                printf("polarizabilities on atoms\n");
                if ( coul->ldmp ) printf("electric field damping applied to polarizable atoms\n");
                for (size_t it=0;it<simu->ntype;it++){
                    if (types[it].lpolar) {
                        printf("polarizability on type %s : \n",types[it].atypit);
                        print_tensor(true, "polit", types[it].polit, 1.0);

                        if ( coul->ldmp ) {
                            printf("damping functions :\n");
                            printf("                    b           c              k\n");
                            for (size_t jt=0;jt<simu->ntype;jt++){ 
                                printf("%s - %s : \n",types[it].atypit,types[jt].atypit);
                                printf("        %12.4lf %12.4lf %12d \n",types[it].pol_damp_b[it][jt], types[it].pol_damp_c[it][jt], types[it].pol_damp_k[it][jt]);
                                printf("     (  %12.4lf %12.4lf %12d)\n",types[it].pol_damp_b[jt][it], types[it].pol_damp_c[jt][it], types[it].pol_damp_k[jt][it]);
                            }
                        }
                        putchar('\n');
                    } else {
                        printf("no polarizability on type %s \n",types[it].atypit);
                    }
                }
            }
        }
    }
}
/******************************************************************************/
#define DEFAULT_HEAD_SAMPLE_CONFIG 5 
void sample_field_coulombic(bool ionode, Global* simu,Ion* ions, char* label, double (*ef)[3],double (*efg)[3][3]){
    int n;
    n= (simu->nion <  DEFAULT_HEAD_SAMPLE_CONFIG) ? simu->nion: DEFAULT_HEAD_SAMPLE_CONFIG;
    if (ionode ) {
        LSEPARATOR;
        printf("              coulombic field sample (first 10) %s\n",label);
        LSEPARATOR;
        printf("   ia atype              Ex              Ex              Ez\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF(3),ions[ia].atypia,ia,ef[ia][0],ef[ia][1],ef[ia][2]);
        }
        printf("   ia atype           EFGxx"
                          "           EFGyy"
                          "           EFGzz"
                          "           EFGxy"
                          "           EFGxz"
                          "           EFGyz\n");
        for (size_t ia=0;ia<n;ia++){
            printf(FORMAT_IONF(6),ions[ia].atypia,ia,
                                                   efg[ia][0][0],efg[ia][1][1],efg[ia][2][2],
                                                   efg[ia][0][1],efg[ia][0][2],efg[ia][0][2]);
        }
        LSEPARATOR;
        putchar('\n');
    }
}

