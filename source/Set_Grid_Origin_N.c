/**********************************************************************
  Set_Grid_Origin_N.c:

     Set_Grid_Origin_N.c is a subrutine to separate lattice in the x direction.

  Log of Set_Grid_Origin_N.c:

     12/Jan/2023  Released by M.Fukuda
***********************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "flpq.h"
#include "mpi.h"
#include <omp.h>


/* Convert a position or displacement to Cartesian bohr using the saved cell. */
static void Plane_Position(const double in[3], int unit, double out[4])
{
  int i,j;
  for(j=1;j<=3;j++){
    if(unit==2){
      out[j]=0.0;
      for(i=1;i<=3;i++) out[j]+=in[i-1]*tv_ori[i][j];
    }
    else out[j]=in[j-1]/(unit==0?BohrR:1.0);
  }
}

static void Plane_Unit_Vector(double x[4])
{
  int j;
  double norm=hypot(hypot(x[1],x[2]),x[3]);
  if(!isfinite(norm) || norm==0.0){
    fprintf(stderr,"Grid.Mode Plane: zero or nonfinite direction\n");
    MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
  }
  for(j=1;j<=3;j++) x[j]/=norm;
}

/* All input methods resolve to the same finite sampling parallelogram. */
static void Resolve_Plane_Geometry(void)
{
  int i,j,axis=1;
  double origin[4],b[4],c[4],n[4],u[4],v[4],dual[4],volume;
  double width,height,angle,cs,sn;
  if(plane_method==0){
    /* Legacy Cartesian inputs are already in bohr. */
    if(plane_origin_unit==2){
      Plane_Position(scf_fixed_dens_origin,2,origin);
      for(j=1;j<=3;j++) scf_fixed_dens_origin[j-1]=origin[j];
    }
    if(plane_vectors_unit==2){
      for(i=1;i<=3;i++){
        Plane_Position(&grid_vec[i][1],2,b);
        for(j=1;j<=3;j++) grid_vec[i][j]=b[j];
      }
    }
    return;
  }

  if(plane_method==1){
    Plane_Position(plane_points[0],plane_unit,origin);
    Plane_Position(plane_points[1],plane_unit,b);
    Plane_Position(plane_points[2],plane_unit,c);
    for(j=1;j<=3;j++){
      grid_vec[1][j]=b[j]-origin[j];
      grid_vec[2][j]=c[j]-origin[j];
    }
    Cross_Product(grid_vec[1],grid_vec[2],n);
    Plane_Unit_Vector(n);
  }
  else {
    Plane_Position(plane_center,plane_unit,origin);
    if(plane_method==2){
      for(j=1;j<=3;j++) n[j]=plane_normal[j-1];
    }
    else {
      /* Reciprocal lattice of the physical cell, omitting the common 2*pi. */
      Cross_Product(tv_ori[2],tv_ori[3],dual);
      volume=Dot_Product(tv_ori[1],dual);
      if(!isfinite(volume) || volume==0.0){
        fprintf(stderr,"Plane.Method Miller: singular physical lattice\n");
        MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
      }
      for(j=1;j<=3;j++) n[j]=0.0;
      for(i=1;i<=3;i++){
        Cross_Product(tv_ori[i%3+1],tv_ori[(i+1)%3+1],dual);
        for(j=1;j<=3;j++) n[j]+=plane_normal[i-1]*dual[j]/volume;
      }
    }
    Plane_Unit_Vector(n);

    /* Project the least-aligned Cartesian axis; ties prefer x, y, z. */
    for(j=2;j<=3;j++) if(fabs(n[j])<fabs(n[axis])) axis=j;
    for(j=1;j<=3;j++) u[j]=(j==axis?1.0:0.0)-n[axis]*n[j];
    Plane_Unit_Vector(u);
    Cross_Product(n,u,v);

    width=plane_size[0]/(plane_size_unit==0?BohrR:1.0);
    height=plane_size[1]/(plane_size_unit==0?BohrR:1.0);
    angle=fmod(plane_rotation,360.0)*PI/180.0;
    cs=cos(angle); sn=sin(angle);
    for(j=1;j<=3;j++){
      grid_vec[1][j]=width*(cs*u[j]+sn*v[j]);
      grid_vec[2][j]=height*(-sn*u[j]+cs*v[j]);
      origin[j]-=0.5*(grid_vec[1][j]+grid_vec[2][j]);
    }
  }

  for(j=1;j<=3;j++){
    grid_vec[3][j]=n[j];  /* auxiliary vector, one bohr */
    scf_fixed_dens_origin[j-1]=origin[j];
  }
  flag_grid_vec=1;
}

void Set_Grid_Origin_N()
{

  int i,j,k,n1;
  int ct_AN;
  double xc,yc,zc,xm,ym,zm;
  double sn1,sn2,sn3;

  if (Dens_Ngrid[0]==0 && Dens_Ngrid[1]==0 && Dens_Ngrid[2]==0){
     Dens_Ngrid[0] = Ngrid1;
     Dens_Ngrid[1] = Ngrid2;
     Dens_Ngrid[2] = Ngrid3;    
  }
  Ngrid1 = Dens_Ngrid[0];
  Ngrid2 = Dens_Ngrid[1];
  Ngrid3 = Dens_Ngrid[2];

  for (i=1; i<=3; i++){
    for (j=1; j<=3; j++){
      tv_ori[i][j] = tv[i][j];
    }
  }

  if(flag_grid_plane) Resolve_Plane_Geometry();

  /*** lattice vectors tv are replaced by grid_vec ***/
  if(flag_grid_vec==1){
    for (i=1; i<=3; i++){
      for (j=1; j<=3; j++){
        tv[i][j] = grid_vec[i][j];
      }
    }
  }

  if (flag_grid_plane){
    double cross[4],norm[4],volume;
    int nprocs;
    MPI_Comm_size(mpi_comm_level1,&nprocs);
    if (Solver==4){
      fprintf(stderr,"Grid.Mode Plane: transport Solver 4 is not supported\n");
      MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
    }
    if ((long long)Ngrid1*Ngrid2 > 2147483647LL/nprocs ||
        (long long)Ngrid1*Ngrid2 < nprocs){
      fprintf(stderr,"Grid.Mode Plane: grid size exceeds MPI/DAT int indexing or is smaller than MPI size\n");
      MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
    }
    for(i=0;i<3;i++){
      if(!isfinite(scf_fixed_dens_origin[i])){
        fprintf(stderr,"Grid.Mode Plane: nonfinite resolved origin\n");
        MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
      }
    }
    for (i=1;i<=3;i++){
      for(j=1;j<=3;j++){
        if(!isfinite(tv[i][j]) || !isfinite(tv_ori[i][j])){
          fprintf(stderr,"Grid.Mode Plane: nonfinite grid/lattice vector\n");
          MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
        }
      }
      norm[i]=sqrt(Dot_Product(tv[i],tv[i]));
    }
    Cross_Product(tv[1],tv[2],cross);
    volume=Dot_Product(cross,tv[3]);
    if (!isfinite(volume) || !isfinite(norm[1]*norm[2]*norm[3]) ||
        fabs(volume)<=1.0e-12*norm[1]*norm[2]*norm[3]){
      fprintf(stderr,"Grid.Mode Plane: Grid_vectors must be linearly independent (third vector is auxiliary)\n");
      MPI_Abort(mpi_comm_level1,EXIT_FAILURE);
    }
  }

  /* the center of the system */

  xc = 0.0;
  yc = 0.0;
  zc = 0.0;

  for (ct_AN=1; ct_AN<=atomnum; ct_AN++){
    xc += Gxyz[ct_AN][1];
    yc += Gxyz[ct_AN][2];
    zc += Gxyz[ct_AN][3];
  }

  xc = xc/(double)atomnum;
  yc = yc/(double)atomnum;
  zc = zc/(double)atomnum;

    /************
     start calc.
    ************/

    /* gtv */

    gtv[1][1] = tv[1][1]/(double)Ngrid1;
    gtv[1][2] = tv[1][2]/(double)Ngrid1;
    gtv[1][3] = tv[1][3]/(double)Ngrid1;

    gtv[2][1] = tv[2][1]/(double)Ngrid2;
    gtv[2][2] = tv[2][2]/(double)Ngrid2;
    gtv[2][3] = tv[2][3]/(double)Ngrid2;

    gtv[3][1] = tv[3][1]/(double)Ngrid3;
    gtv[3][2] = tv[3][2]/(double)Ngrid3;
    gtv[3][3] = tv[3][3]/(double)Ngrid3;

    sn1 = 0.5*( (Ngrid1+1) % 2 ); 
    sn2 = 0.5*( (Ngrid2+1) % 2 ); 
    sn3 = 0.5*( (Ngrid3+1) % 2 ); 

    xm = ( (double)(Ngrid1/2) - sn1 )*gtv[1][1]
       + ( (double)(Ngrid2/2) - sn2 )*gtv[2][1]
       + ( (double)(Ngrid3/2) - sn3 )*gtv[3][1];

    ym = ( (double)(Ngrid1/2) - sn1 )*gtv[1][2]
       + ( (double)(Ngrid2/2) - sn2 )*gtv[2][2]
       + ( (double)(Ngrid3/2) - sn3 )*gtv[3][2];

    zm = ( (double)(Ngrid1/2) - sn1 )*gtv[1][3]
       + ( (double)(Ngrid2/2) - sn2 )*gtv[2][3]
       + ( (double)(Ngrid3/2) - sn3 )*gtv[3][3];

    
    if (!flag_grid_plane && 1.0e+8<scf_fixed_dens_origin[0] ){
      Grid_Origin[1] = xc - xm;
    }
    else{
         Grid_Origin[1] = scf_fixed_dens_origin[0];
    }
    if (!flag_grid_plane && 1.0e+8<scf_fixed_dens_origin[1] ){
      Grid_Origin[2] = yc - ym;
    }
    else{
         Grid_Origin[2] = scf_fixed_dens_origin[1];
    }
    if (!flag_grid_plane && 1.0e+8<scf_fixed_dens_origin[2] ){
      Grid_Origin[3] = zc - zm;
    }
    else{
         Grid_Origin[3] = scf_fixed_dens_origin[2];
    }


    Grid_Origin_N = (double**)malloc(sizeof(double*)*(Ngrid1));
    for (n1=0; n1<Ngrid1; n1++){
      Grid_Origin_N[n1] = (double*)malloc(sizeof(double)*(4));
    }

    for (n1=0; n1<Ngrid1; n1++){
      Grid_Origin_N[n1][1] = (double)n1*gtv[1][1] + Grid_Origin[1];
      Grid_Origin_N[n1][2] = (double)n1*gtv[1][2] + Grid_Origin[2];
      Grid_Origin_N[n1][3] = (double)n1*gtv[1][3] + Grid_Origin[3];
    }

}

