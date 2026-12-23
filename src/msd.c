#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "io.h"
#include "control.h"
#include "constants.h"
#include "check_string.h"
#include "msd.h"

/* index of (block ib, element ie, ion/type k) */
#define IX(ib,ie,k,nk) ( ( (size_t)(ib) * msd->nblcel + (ie) ) * (nk) + (k) )

/******************************************************************************/
MSDInfo* init_msd(bool ionode, char* filename, Global* simu, double dt, int npropr)
{
    MSDInfo* msd=malloc(sizeof(MSDInfo));
    msd->algo=0;
    msd->nblcel=10;
    msd->nblocks=20;
    msd->tcormax=100.0;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_string(ionode,fp,buffer,"msdalgo",&msd->algo,MSDALGO);
        read_int(ionode,fp,buffer,"nblcel",&msd->nblcel);
        read_int(ionode,fp,buffer,"nblocks",&msd->nblocks);
        read_double(ionode,fp,buffer,"tcormax",&msd->tcormax);
    }
    fclosep(ionode,fp);

    msd->tcormax *= TIME_UNIT;
    msd->dtime    = npropr * dt;
    msd->n        = 0;
    msd->nmsd     = 0;
    msd->nion     = simu->nion;
    msd->ntype    = simu->ntype;
    size_t nx = (size_t) msd->nblocks * msd->nblcel * msd->nion;
    size_t na = (size_t) msd->nblocks * msd->nblcel * (msd->ntype+1);
    msd->x    = calloc(nx,sizeof(double));
    msd->y    = calloc(nx,sizeof(double));
    msd->z    = calloc(nx,sizeof(double));
    msd->aver = calloc(na,sizeof(double));
    msd->cnt  = calloc(na,sizeof(long));
    msd->ibl  = calloc(msd->nblocks,sizeof(int));

    if (ionode) {
        printlabel(true,"mean square displacement (lmsd)");
        if (msd->algo==0) printf("using on-the-fly order-n frenkel-smit algorithm\n");
        if (msd->algo==1) {
            printf("using on-the-fly multi-window algorithm\n");
            printf("Dubbeldam et al. Molecular Simulation v35 n12 (2009) p1084\n");
        }
        printf("maximum time correlation     (tcormax)  = %10.4f ps\n",msd->tcormax/TIME_UNIT);
        printf("max number of blocks         (nblocks)  = %10d\n",msd->nblocks);
        printf("max number of block elements (nblcel)   = %10d\n",msd->nblcel);
        printf("output file                             : MSDFF\n");
    }
    return msd;
}

/******************************************************************************/
/* number of blocks in use after nmsd samples (as in mdff)                    */
static int msd_nblocks(MSDInfo* msd)
{
    int iblm = 1;
    int ii   = msd->nmsd / msd->nblcel;
    while (ii != 0) {
        iblm++;
        ii /= msd->nblcel;
        double xtime = msd->dtime * pow((double) msd->nblcel, (double) iblm);
        if (xtime > msd->tcormax) ii = 0;
    }
    return (iblm < msd->nblocks) ? iblm : msd->nblocks;
}

/******************************************************************************/
/* order-n algorithm (Frenkel and Smit, algorithm 9) : the block ib stores the
   sums of the last 1..nblcel velocities (ib = 0) or of the block ib-1 sums.
   aver(ib,ie) gets the displacement over (ie+1) * dtime * nblcel^ib         */
static void msd_frenkel(MSDInfo* msd, Ion* ions)
{
    size_t nk = msd->ntype+1;
    for (int ib=0; ib<msd->n; ib++) {
        int iblock = (int) lround(pow((double) msd->nblcel, (double) ib));
        if ( msd->nmsd % iblock != 0 ) continue;
        msd->ibl[ib]++;
        int cbl = (msd->ibl[ib] < msd->nblcel) ? msd->ibl[ib] : msd->nblcel;
        for (size_t ia=0; ia<msd->nion; ia++) {
            size_t it = ions[ia].typia + 1;
            double dx,dy,dz;
            if (ib==0) {
                dx = ions[ia].vx; dy = ions[ia].vy; dz = ions[ia].vz;
            } else {
                dx = msd->x[IX(ib-1,0,ia,msd->nion)];
                dy = msd->y[IX(ib-1,0,ia,msd->nion)];
                dz = msd->z[IX(ib-1,0,ia,msd->nion)];
            }
            for (int ie=0; ie<cbl; ie++) {
                int inp = ie;
                if ( msd->ibl[ib] > msd->nblcel ) inp = ie + 1;
                size_t k = IX(ib,ie,ia,msd->nion), kp = IX(ib,inp,ia,msd->nion);
                if ( ie < cbl-1 ) {
                    msd->x[k] = msd->x[kp] + dx;
                    msd->y[k] = msd->y[kp] + dy;
                    msd->z[k] = msd->z[kp] + dz;
                } else {
                    msd->x[k] = dx; msd->y[k] = dy; msd->z[k] = dz;
                }
            }
            for (int ie=0; ie<cbl; ie++) {
                size_t k = IX(ib,cbl-1-ie,ia,msd->nion);
                double r2 = ( msd->x[k]*msd->x[k] + msd->y[k]*msd->y[k] + msd->z[k]*msd->z[k] )
                          * msd->dtime * msd->dtime;
                msd->cnt [IX(ib,ie,0,nk)]++;
                msd->cnt [IX(ib,ie,it,nk)]++;
                msd->aver[IX(ib,ie,0,nk)]  += r2;
                msd->aver[IX(ib,ie,it,nk)] += r2;
            }
        }
    }
}

/******************************************************************************/
/* multiple window algorithm : the block ib stores the last nblcel positions
   (sampled every nblcel^ib samples) ; each new position is paired with all the
   stored ones, so that each pair is counted once. aver(ib,ie) : lag ie        */
static void msd_multiwindow(MSDInfo* msd, Ion* ions)
{
    size_t nk = msd->ntype+1;
    int last = msd->nblcel-1;
    for (int ib=0; ib<msd->n; ib++) {
        int iblock = (int) lround(pow((double) msd->nblcel, (double) ib));
        if ( msd->nmsd % iblock != 0 ) continue;
        if ( msd->ibl[ib] < msd->nblcel ) msd->ibl[ib]++;
        int cbl = msd->ibl[ib];
        for (size_t ia=0; ia<msd->nion; ia++) {
            size_t it = ions[ia].typia + 1;
            for (int ie=msd->nblcel-cbl+1; ie<=last; ie++) {
                msd->x[IX(ib,ie-1,ia,msd->nion)] = msd->x[IX(ib,ie,ia,msd->nion)];
                msd->y[IX(ib,ie-1,ia,msd->nion)] = msd->y[IX(ib,ie,ia,msd->nion)];
                msd->z[IX(ib,ie-1,ia,msd->nion)] = msd->z[IX(ib,ie,ia,msd->nion)];
            }
            size_t kl = IX(ib,last,ia,msd->nion);
            msd->x[kl] = ions[ia].rx; msd->y[kl] = ions[ia].ry; msd->z[kl] = ions[ia].rz;
            for (int lag=0; lag<cbl; lag++) {
                size_t k0 = IX(ib,last-lag,ia,msd->nion);
                double ddx = msd->x[kl]-msd->x[k0];
                double ddy = msd->y[kl]-msd->y[k0];
                double ddz = msd->z[kl]-msd->z[k0];
                double r2  = ddx*ddx + ddy*ddy + ddz*ddz;
                msd->cnt [IX(ib,lag,0,nk)]++;
                msd->cnt [IX(ib,lag,it,nk)]++;
                msd->aver[IX(ib,lag,0,nk)]  += r2;
                msd->aver[IX(ib,lag,it,nk)] += r2;
            }
        }
    }
}

/******************************************************************************/
void msd_sample(MSDInfo* msd, Ion* ions)
{
    msd->nmsd++;
    msd->n = msd_nblocks(msd);
    if (msd->algo==0) msd_frenkel(msd,ions);
    else              msd_multiwindow(msd,ions);
}

/******************************************************************************/
/* MSDFF : t (ps)  msd all  msd type 1 ... (A^2)  number of samples (all ions)
   only the lags with at least nblcel*nion samples are written               */
void write_msd(bool ionode, MSDInfo* msd)
{
    if (!ionode) return;
    size_t nk = msd->ntype+1;
    FILE* fp=fopen("MSDFF","w");
    fprintf(fp,"# nblcel = %6d nblocks = %6d tcormax = %10.4f\n",msd->nblcel,msd->nblocks,msd->tcormax/TIME_UNIT);
    fprintf(fp,"# t(ps) msd(A^2) : all, then each type ; number of samples\n");
    for (int ib=0; ib<msd->n; ib++) {
        int cbl = (msd->ibl[ib] < msd->nblcel) ? msd->ibl[ib] : msd->nblcel;
        double tblock = msd->dtime / TIME_UNIT * pow((double) msd->nblcel, (double) ib);
        for (int ie=0; ie<cbl; ie++) {
            /* frenkel : element ie is the lag ie+1 ; multwin : lag ie (lag 0 not written) */
            int lag = (msd->algo==0) ? ie+1 : ie;
            if (lag==0) continue;
            if ( msd->cnt[IX(ib,ie,0,nk)] < (long) msd->nblcel * (long) msd->nion ) continue;
            fprintf(fp,"  %16.8e", lag * tblock);
            for (size_t it=0; it<nk; it++) {
                long c = msd->cnt[IX(ib,ie,it,nk)];
                fprintf(fp,"  %16.8e", c ? msd->aver[IX(ib,ie,it,nk)] / (double) c : 0.0);
            }
            fprintf(fp,"  %10ld\n", msd->cnt[IX(ib,ie,0,nk)]);
        }
    }
    fclose(fp);
}

/******************************************************************************/
void free_msd(MSDInfo* msd)
{
    free(msd->x); free(msd->y); free(msd->z);
    free(msd->aver); free(msd->cnt); free(msd->ibl);
    free(msd);
}

/******************************************************************************/
VacfInfo* init_vacf(bool ionode, char* filename, Global* simu, double dt, int npropr)
{
    VacfInfo* vacf=malloc(sizeof(VacfInfo));
    vacf->it0=1;
    vacf->tdifmax=100.0;

    char buffer[MAX_LEN+1];
    FILE* fp=fopen_control(ionode, filename);
    while (EOF != fscanf(fp, SCAN_WORD"\n", buffer)) {
        read_int(ionode,fp,buffer,"it0",&vacf->it0);
        read_double(ionode,fp,buffer,"tdifmax",&vacf->tdifmax);
    }
    fclosep(ionode,fp);
    if (vacf->it0 < 1) vacf->it0 = 1;

    vacf->tdifmax *= TIME_UNIT;
    vacf->dtime    = npropr * dt;
    vacf->tvacf    = 0;
    vacf->t0       = 0;
    vacf->nion     = simu->nion;
    /* lags 0 .. tdifmax/dtime and the origins that can still be used */
    vacf->tmax     = (int) floor(vacf->tdifmax / vacf->dtime + 1e-9) + 1;
    vacf->nt0      = vacf->tmax / vacf->it0 + 1;
    vacf->ttv0     = calloc(vacf->nt0,sizeof(int));
    vacf->vx0      = calloc((size_t) vacf->nt0*vacf->nion,sizeof(double));
    vacf->vy0      = calloc((size_t) vacf->nt0*vacf->nion,sizeof(double));
    vacf->vz0      = calloc((size_t) vacf->nt0*vacf->nion,sizeof(double));
    vacf->vacff    = calloc(vacf->tmax,sizeof(double));
    vacf->nvacf    = calloc(vacf->tmax,sizeof(long));

    if (ionode) {
        printlabel(true,"velocity auto-correlation function (lvacf)");
        printf("tdifmax (maximum correlation time)    = %10.4f ps\n",vacf->tdifmax/TIME_UNIT);
        printf("it0 (samples between time origins)    = %10d\n",vacf->it0);
        printf("output file                           : VACFFF\n");
    }
    return vacf;
}

/******************************************************************************/
void vacf_sample(VacfInfo* vacf, Ion* ions)
{
    vacf->tvacf++;
    if ( vacf->tvacf % vacf->it0 == 0 ) {
        int ttel = vacf->t0 % vacf->nt0;
        vacf->t0++;
        vacf->ttv0[ttel] = vacf->tvacf;
        for (size_t ia=0; ia<vacf->nion; ia++) {
            vacf->vx0[ttel*vacf->nion+ia] = ions[ia].vx;
            vacf->vy0[ttel*vacf->nion+ia] = ions[ia].vy;
            vacf->vz0[ttel*vacf->nion+ia] = ions[ia].vz;
        }
    }
    int nt = (vacf->t0 < vacf->nt0) ? vacf->t0 : vacf->nt0;
    for (int t=0; t<nt; t++) {
        int lag = vacf->tvacf - vacf->ttv0[t];
        if ( lag >= vacf->tmax ) continue;
        double s = 0.0;
        for (size_t ia=0; ia<vacf->nion; ia++) {
            s += ions[ia].vx * vacf->vx0[t*vacf->nion+ia]
               + ions[ia].vy * vacf->vy0[t*vacf->nion+ia]
               + ions[ia].vz * vacf->vz0[t*vacf->nion+ia];
        }
        vacf->vacff[lag] += s;
        vacf->nvacf[lag]++;
    }
}

/******************************************************************************/
/* VACFFF : t (ps)  Z(t) = <v(0).v(t)> (A^2/ps^2)  Z(t)/Z(0)  D(t) (A^2/ps)
   with D(t) = 1/3 int_0^t Z (trapezoidal rule) : D is the plateau of D(t)   */
void write_vacf(bool ionode, VacfInfo* vacf)
{
    if (!ionode || vacf->tvacf == 0) return;
    double dtps = vacf->dtime / TIME_UNIT;
    double z0 = 0.0, zprev = 0.0, dif = 0.0, tlast = 0.0;
    FILE* fp=fopen("VACFFF","w");
    fprintf(fp,"# t(ps)  Z(t)=<v(0).v(t)>(A^2/ps^2)  Z(t)/Z(0)  D(t)=1/3*int_0^t Z (A^2/ps)\n");
    for (int i=0; i<vacf->tmax; i++) {
        if (vacf->nvacf[i] == 0) break;
        double z = vacf->vacff[i] / ( (double) vacf->nion * (double) vacf->nvacf[i] ) * TIME_UNIT * TIME_UNIT;
        if (i==0) z0 = z;
        else      dif += 0.5 * ( zprev + z ) * dtps / 3.0;
        zprev = z;
        tlast = i * dtps;
        fprintf(fp,"%16.8e%16.8e%16.8e%16.8e\n", tlast, z, z/z0, dif);
    }
    fclose(fp);
    putchar('\n');
    printf("velocity auto-correlation function : VACFFF\n");
    printf("   number of samples        : %8d\n",vacf->tvacf);
    printf("   number of time origins   : %8d\n",vacf->t0);
    printf("   time between samples     : %8.5f ps\n",dtps);
    printf("   time between origins     : %8.5f ps\n",dtps*vacf->it0);
    printf("   diffusion coef. D(t=%.3f ps) = %12.5e A^2/ps = %12.5e cm^2/s\n",tlast,dif,dif*1e-4);
}

/******************************************************************************/
void free_vacf(VacfInfo* vacf)
{
    free(vacf->ttv0); free(vacf->vx0); free(vacf->vy0); free(vacf->vz0);
    free(vacf->vacff); free(vacf->nvacf);
    free(vacf);
}
