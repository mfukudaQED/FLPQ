/* Optional PAO evaluation; ddChi ordering is unchanged. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "flpq.h"
#include "PAO_Eval.h"

int PAO_Radial_Method=0, PAO_Angular_Method=0, PAO_Margin_Explicit=0;
double PAO_Radial_Margin=0.1;
char PAO_Spline_Directory[500]="./PAO_Spline";
typedef struct {int n,m,d; double *edge,*coef;} Radial;
static Radial (*tab)[4];
static void fail(const char *msg,const char *path){
  fprintf(stderr,"[FLPQ PAO] %s: %s\n",msg,path);
  MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
}
static void *alloc(size_t n,size_t s){
  void *p=calloc(n,s); if(!p) fail("allocation failed","PAO"); return p;
}
void PAO_Init(void){
  int w,l,mul,i,k,j,n,mesh,version,lg,ng,rank; double rc,a,b;
  char path[1000],magic[32]; FILE *fp;
  if(!PAO_Radial_Method && !PAO_Angular_Method) return;
  for(w=0;w<SpeciesNum;w++)
    if(Spe_MaxL_Basis[w]>3) fail("optional evaluator supports s through f only","basis");
  if(!PAO_Radial_Method) return;
  tab=alloc(SpeciesNum,sizeof(*tab));
  for(w=0;w<SpeciesNum;w++){
    snprintf(path,sizeof(path),"%s/species_%d.spline",PAO_Spline_Directory,w);
    fp=fopen(path,"r"); if(!fp) fail("cannot read spline table",path);
    if(fscanf(fp,"%31s%d%lf%d%d",magic,&version,&rc,&mesh,&ng)!=5 ||
       strcmp(magic,"FLPQ_SPLINE") || version!=1 || !isfinite(rc) ||
       fabs(rc-Spe_Atom_Cut1[w])>1e-8 || mesh!=Spe_Num_Mesh_PAO[w] ||
       ng!=Spe_MaxL_Basis[w]+1) fail("incompatible header",path);
    for(l=0;l<ng;l++){
      Radial *t=&tab[w][l];
      if(fscanf(fp,"%d%d%d%d",&lg,&t->m,&t->n,&t->d)!=4 ||
         lg!=l || t->m!=Spe_Num_Basis[w][l] || t->n<1 || t->n>100000 ||
         t->d<l+7 || t->d>16) fail("incompatible radial block",path);
      /* A few source anchors detect accidental species/table substitution. */
      for(mul=0;mul<t->m;mul++) for(k=0;k<3;k++){
        i=(k==0?0:k==1?mesh/2:mesh*3/4);
        if(fscanf(fp,"%lf%lf",&a,&b)!=2 || !isfinite(a) || !isfinite(b) ||
           fabs(a-Spe_PAO_RV[w][i])>1e-9*(1+fabs(a)) ||
           fabs(b-Spe_PAO_RWF[w][l][mul][i])>1e-8*(1+fabs(b)))
          fail("source PAO anchor mismatch",path);
      }
      t->edge=alloc(t->n+1,sizeof(double));
      t->coef=alloc((size_t)t->n*4*t->m*t->d,sizeof(double));
      for(i=0;i<=t->n;i++) if(fscanf(fp,"%lf",&t->edge[i])!=1 ||
          !isfinite(t->edge[i]) || (i && t->edge[i]<=t->edge[i-1]))
        fail("invalid knots",path);
      if(t->edge[0]!=0 || fabs(t->edge[t->n]-rc)>1e-10)
        fail("incorrect spline endpoints",path);
      for(i=0;i<t->n;i++) for(k=0;k<4;k++) for(mul=0;mul<t->m;mul++)
        for(j=0;j<t->d;j++){
          double *v=&t->coef[(((size_t)i*4+k)*t->m+mul)*t->d+j];
          if(fscanf(fp,"%lf",v)!=1 || !isfinite(*v)) fail("invalid spline coefficient",path);
        }
    }
    fclose(fp);
  }
  MPI_Comm_rank(mpi_comm_level1,&rank);
  if(rank==Host_ID) printf("[FLPQ PAO] Loaded spline tables for %d species\n",SpeciesNum);
}
void PAO_Free(void){
  int w,l;if(!tab)return;
  for(w=0;w<SpeciesNum;w++)for(l=0;l<4;l++){free(tab[w][l].edge);free(tab[w][l].coef);}
  free(tab);tab=NULL;
}
void PAO_Radial_Spline(int w,int l,int m,double r,double out[3]){
  const Radial *t=&tab[w][l];int lo=0,hi=t->n,k,j,i;double u,h,v;
  out[0]=out[1]=out[2]=0;
  if(r>=t->edge[hi])return;
  while(hi-lo>1){i=(lo+hi)/2;if(r<t->edge[i])hi=i;else lo=i;}
  h=t->edge[lo+1]-t->edge[lo];u=(r-t->edge[lo])/h;
  if(lo==t->n-1)u=(t->edge[lo+1]-r)/h;
  for(k=0;k<3;k++){
    const double *c=t->coef+(((size_t)lo*4+k)*t->m+m)*t->d;
    v=0;for(j=t->d-1;j>=0;j--)v=v*u+c[j];out[k]=v;
  }
}
/* Four-point Hermite reference with safe endpoint extrapolation. */
static void legacy_radial(int w,int l,int m,double r,double v[3]){
  double *g=Spe_PAO_RV[w],*f=Spe_PAO_RWF[w][l][m];
  int n=Spe_Num_Mesh_PAO[w],lo=0,hi=n-1,j;
  double a,b,c,d,h1,h,h3,t,delta,g1,g2,e,z,rm;
  if(r>Spe_Atom_Cut1[w]*exp(-PAO_Radial_Margin)){v[0]=v[1]=v[2]=0;return;}
  if(n<6)fail("too few radial knots","legacy");
  if(r<g[0]){
    rm=g[4];legacy_radial(w,l,m,rm,v);
    /* Regular origin continuation, exact for s/p and leading r^l for d/f. */
    if(l==0){b=v[1]/(2*rm);a=v[0]-b*rm*rm;v[0]=a+b*r*r;v[1]=2*b*r;v[2]=2*b;}
    else {a=v[0]/pow(rm,l);b=(v[1]-l*v[0]/rm)/(2*pow(rm,l+1));a-=b*rm*rm;
      v[0]=pow(r,l)*(a+b*r*r);
      v[1]=(l?l*pow(r,l-1)*a:0)+(l+2)*b*pow(r,l+1);
      v[2]=(l>=2?l*(l-1)*a*pow(r,l-2):0)+(l+2)*(l+1)*b*pow(r,l);}
    return;
  }
  while(hi-lo>1){j=(hi+lo)/2;if(g[j]<r)lo=j;else hi=j;}
  j=hi;if(j<2)j=2;if(j>n-2)j=n-2;
  h1=g[j-1]-g[j-2];h=g[j]-g[j-1];h3=g[j+1]-g[j];
  delta=f[j]-f[j-1];
  g1=delta*h1/h/(h1+h)+(f[j-1]-f[j-2])*h/h1/(h1+h);
  g2=(f[j+1]-f[j])*h/h3/(h+h3)+delta*h3/h/(h+h3);
  b=h*g1;e=3*delta-h*(2*g1+g2);z=-2*delta+h*(g1+g2);t=(r-g[j-1])/h;
  v[0]=f[j-1]+t*(b+t*(e+t*z));v[1]=(b+t*(2*e+3*t*z))/h;v[2]=(2*e+6*t*z)/(h*h);
}
/* OpenMX ordering and normalization, regular solid harmonics. */
typedef struct {double c;int p[3];} Term;
static const Term harm[16][3]={
 {{.282094791773878,{0,0,0}}},
 {{.48860251190292,{1,0,0}}},{{.48860251190292,{0,1,0}}},{{.48860251190292,{0,0,1}}},
 {{.63078313050504,{0,0,2}},{-.31539156525252,{2,0,0}},{-.31539156525252,{0,2,0}}},
 {{.54627421529604,{2,0,0}},{-.54627421529604,{0,2,0}}},
 {{1.09254843059208,{1,1,0}}},{{1.09254843059208,{1,0,1}}},{{1.09254843059208,{0,1,1}}},
 {{.746352665180232,{0,0,3}},{-1.119528997770348,{2,0,1}},{-1.119528997770348,{0,2,1}}},
 {{1.828183197857864,{1,0,2}},{-.457045799464466,{3,0,0}},{-.457045799464466,{1,2,0}}},
 {{1.828183197857864,{0,1,2}},{-.457045799464466,{2,1,0}},{-.457045799464466,{0,3,0}}},
 {{1.44530572132028,{2,0,1}},{-1.44530572132028,{0,2,1}}},
 {{2.89061144264055,{1,1,1}}},
 {{.590043589926644,{3,0,0}},{-1.770130769779932,{1,2,0}}},
 {{1.770130769779932,{2,1,0}},{-.590043589926644,{0,3,0}}}
};
static double hd(int l,int m,double p[3][4],int a,int b){
  int i,j,k,n[3]={0,0,0};double s=0,v;const Term *t=harm[l*l+m];
  if(a>=0)n[a]++;if(b>=0)n[b]++;
  for(i=0;i<3;i++){
    v=t[i].c;if(v==0)continue;
    for(j=0;j<3;j++){k=t[i].p[j];if(k<n[j]){v=0;break;}
      if(n[j])v*=k;if(n[j]==2)v*=k-1;v*=p[j][k-n[j]];
    }s+=v;
  }return s;
}
static void regular_factor(int w,int l,int m,double r,double f[3]){
  double v[3],q,h,u,c[4],z[3];int k,j;
  if(PAO_Radial_Method && r<=tab[w][l].edge[1]){
    const Radial *t=&tab[w][l];const double *a=t->coef+m*t->d;
    h=t->edge[1];q=(r/h)*(r/h);
    for(j=0;j<4;j++)c[j]=a[l+2*j]/pow(h,l);
    z[0]=((c[3]*q+c[2])*q+c[1])*q+c[0];
    z[1]=((3*c[3]*q+2*c[2])*q+c[1])/(h*h);
    z[2]=(6*c[3]*q+2*c[2])/(h*h*h*h);
    f[0]=z[0]; f[1]=2*z[1]; f[2]=4*z[2]; /* F'/r and (F''-F'/r)/r^2 */
  }else{
    if(!PAO_Radial_Method && r<Spe_PAO_RV[w][0]){
      h=Spe_PAO_RV[w][4];legacy_radial(w,l,m,h,v);
      c[1]=(v[1]-l*v[0]/h)/(2*pow(h,l+1));c[0]=v[0]/pow(h,l)-c[1]*h*h;
      f[0]=c[0]+c[1]*r*r;f[1]=2*c[1];f[2]=0;return;
    }
    if(PAO_Radial_Method)PAO_Radial_Spline(w,l,m,r,v);else legacy_radial(w,l,m,r,v);
    u=pow(r,-l);f[0]=u*v[0];f[1]=u*(v[1]-l*v[0]/r)/r;
    f[2]=u*(v[2]-(2*l+1)*v[1]/r+l*(l+2)*v[0]/(r*r))/(r*r);
  }
}
void PAO_Cartesian(int w,int atom,double x,double y,double z,double **out){
  double a[3]={x,y,z},p[3][4],r=hypot(hypot(x,y),z),f[3],H,g[3],d[3][3];
  int l,m,mu,i,j,k=0,s;
  (void)atom;
  for(i=0;i<3;i++){p[i][0]=1;for(j=1;j<4;j++)p[i][j]=p[i][j-1]*a[i];}
  for(l=0;l<=Spe_MaxL_Basis[w];l++)for(mu=0;mu<Spe_Num_Basis[w][l];mu++){
    if((PAO_Radial_Method && r>=Spe_Atom_Cut1[w]) || (!PAO_Radial_Method && r>Spe_Atom_Cut1[w]*exp(-PAO_Radial_Margin)))
      f[0]=f[1]=f[2]=0;
    else regular_factor(w,l,mu,r,f);
    for(m=0;m<2*l+1;m++,k++){
      H=hd(l,m,p,-1,-1);out[0][k]=f[0]*H;
      for(i=0;i<3;i++){g[i]=hd(l,m,p,i,-1);out[1+i][k]=f[1]*a[i]*H+f[0]*g[i];}
      for(i=0;i<3;i++)for(j=i;j<3;j++)
        d[i][j]=d[j][i]=(f[1]*(i==j)+f[2]*a[i]*a[j])*H+f[1]*(a[i]*g[j]+a[j]*g[i])+f[0]*hd(l,m,p,i,j);
      out[4][k]=d[0][0]+d[1][1]+d[2][2];
      out[5][k]=d[0][0];out[6][k]=d[1][1];out[7][k]=d[2][2];
      out[8][k]=d[0][1];out[9][k]=d[1][2];out[10][k]=d[2][0];
    }
  }
}
void PAO_Contract_New(int atom,double x,double y,double z,double **out){
  int w=WhatSpecies[F_M2G[atom]],n=Spe_Total_NO[w],l,mu,m,p,j,base=0,k=0;
  double *buf=alloc((size_t)11*n,sizeof(double)),*v[11];
  for(j=0;j<11;j++)v[j]=buf+j*n;
  Get_ddOrbitals(w,x,y,z,v);
  for(l=0;l<=Spe_MaxL_Basis[w];l++){
    for(mu=0;mu<Spe_Num_CBasis[w][l];mu++)for(m=0;m<2*l+1;m++,k++){
      int np=Spe_Specified_Num[w][k];
      if(np>Spe_Num_Basis[w][l])fail("invalid contraction multiplicity","PAO");
      for(j=0;j<11;j++){
        double sum=0;for(p=0;p<np;p++)sum+=CntCoes[atom][k][p]*v[j][base+p*(2*l+1)+m];
        out[j][k]=sum;
      }
    }
    base+=Spe_Num_Basis[w][l]*(2*l+1);
  }
  free(buf);
}
