/* Lightweight integration smoke test: no SCF or grid calculation. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "../source/flpq.h"
#include "../source/PAO_Eval.h"
static void require(int ok,const char *msg){if(!ok){fprintf(stderr,"%s\n",msg);MPI_Abort(MPI_COMM_WORLD,1);}}
int main(int argc,char **argv){
  int counts[3]={3,2,1},cnum[3]={1,1,1},*bc[1]={counts},*cc[1]={cnum};
  int ns[1]={14},nc[1]={9},mesh[1]={500},maxl[1]={2},spec[3]={0,0,0},map[3]={0,1,2};
  int specified[14],*sp[1]={specified};double coeff[9][3],*cp[9],**ca[3]={NULL,cp,cp};
  double rc[1]={9},rv[500],*rvp[1]={rv},f[3][3][500],*fp[3][3],**lp[3],***wp[1]={lp};
  double buf[11][14],buf2[11][14],cnt[11][9],*d[11],*d2[11],*cd[11];
  int i,j,l,m,k,a,b,caseid,n=14,base; double x,z,row[17],err=0,ce=0,cut=0,maxaxis=0;
  char line[2048],tag[80]; FILE *in;
  MPI_Init(&argc,&argv);mpi_comm_level1=MPI_COMM_WORLD;
  require(argc==3,"usage: smoke PAO spline-dir");
  SpeciesNum=1;Spe_MaxL_Basis=maxl;Spe_Num_Mesh_PAO=mesh;Spe_Num_Basis=bc;Spe_Num_CBasis=cc;
  Spe_Total_NO=ns;Spe_Total_CNO=nc;Spe_Atom_Cut1=rc;Spe_PAO_RV=rvp;Spe_PAO_RWF=wp;
  Spe_Specified_Num=sp;CntCoes=ca;WhatSpecies=spec;F_M2G=map;M2G=map;
  List_YOUSO[25]=2;List_YOUSO[24]=3;List_YOUSO[7]=14;
  in=fopen(argv[1],"r");require(in!=NULL,"PAO open failed");
  for(l=0;l<3;l++){
    lp[l]=fp[l];for(m=0;m<counts[l];m++)fp[l][m]=f[l][m];
    snprintf(tag,sizeof(tag),"<pseudo.atomic.orbitals.L=%d",l);
    do{require(fgets(line,sizeof(line),in)!=NULL,"PAO block missing");}while(strncmp(line,tag,strlen(tag)));
    for(i=0;i<500;i++){
      for(j=0;j<17;j++)require(fscanf(in,"%lf",&row[j])==1,"PAO row read failed");
      rv[i]=row[1];for(m=0;m<counts[l];m++)f[l][m][i]=row[m+2];
    }
  }
  fclose(in);
  for(i=0;i<11;i++){d[i]=buf[i];d2[i]=buf2[i];cd[i]=cnt[i];}
  for(l=0,k=0;l<3;l++)for(m=0;m<2*l+1;m++,k++){
    cp[k]=coeff[k];specified[k]=counts[l];for(j=0;j<counts[l];j++)coeff[k][j]=j?-.2:.7;
  }
  PAO_Radial_Method=1;PAO_Angular_Method=1;strcpy(PAO_Spline_Directory,argv[2]);PAO_Init();
  for(caseid=0;caseid<6;caseid++){
    PAO_Radial_Method=caseid>=4;PAO_Angular_Method=caseid==2||caseid==3||caseid==5;
    PAO_Radial_Margin=caseid==0||caseid==2?.1:0;PAO_Margin_Explicit=1;
    Get_ddOrbitals(0,1.3,.8,.6,d);
    for(i=0;i<11;i++)for(j=0;j<n;j++)require(isfinite(d[i][j]),"nonfinite primitive");
    Get_Cnt_ddOrbitals(2,1.3,.8,.6,cd);
    for(l=0,base=0,k=0;l<3;base+=counts[l]*(2*l+1),l++)for(m=0;m<2*l+1;m++,k++)
      for(i=0;i<11;i++){
        z=0;for(j=0;j<counts[l];j++)z+=coeff[k][j]*d[i][base+j*(2*l+1)+m];
        ce=fmax(ce,fabs(z-cd[i][k]));
      }
    printf("case %d finite, contracted linear combination checked\n",caseid+1);
  }
  PAO_Radial_Method=1;PAO_Angular_Method=0;Get_ddOrbitals(0,1.3,.8,.6,d);
  PAO_Angular_Method=1;Get_ddOrbitals(0,1.3,.8,.6,d2);
  for(i=0;i<11;i++)for(j=0;j<n;j++)err=fmax(err,fabs(d[i][j]-d2[i][j]));
  for(a=0;a<4;a++){
    x=a==0?0:a==1?1e-10:0;z=a==2?-2:a==3?9:a==0?0:2;
    Get_ddOrbitals(0,x,0,z,d);
    for(i=0;i<11;i++)for(j=0;j<n;j++){
      require(isfinite(d[i][j]),"nonfinite polar/origin point");
      if(a==3)cut=fmax(cut,fabs(d[i][j]));else maxaxis=fmax(maxaxis,fabs(d[i][j]));
    }
  }
  printf("spline angular max difference %.6e, contraction %.6e, cutoff %.6e, axis finite max %.6e\n",err,ce,cut,maxaxis);
  require(err<1e-9 && ce<1e-12 && cut==0,"PAO smoke mismatch");
  PAO_Free();MPI_Finalize();return 0;
}
