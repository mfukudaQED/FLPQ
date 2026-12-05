#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <ctype.h>
#include "Inputtools.h"
#include "mpi.h"
#include <omp.h>
#include "flpq.h"
#include "PAO_Eval.h"



#define MAXBUF 1024


int FLPQ_Output_Stress_Decomposition = 0;
int FLPQ_Output_Kinetic_Decomposition = 0;
int FLPQ_Output_Format = 0; /* legacy=0, hdf5=1, both=2 */
char FLPQ_Output_Quantities[1024] = "all";
int FLPQ_HDF5_Precision = 64; /* float64=64, float32=32 */
int FLPQ_HDF5_Compression = 1; /* none=0, gzip=1 */
int FLPQ_HDF5_GzipLevel = 4;
int FLPQ_HDF5_OnExisting = 0; /* error=0, replace=1 */
int FLPQ_HDF5_ChunkY = 16;
int FLPQ_HDF5_ChunkZ = 128;
int FLPQ_HDF5_BlockPoints = 512;
int FLPQ_HDF5_LogPerformance = 0;


/* Parse the whole value because Output.Quantities may contain commas and spaces.
 * Unlike the generic single-token input helpers, this rejects duplicate,
 * overlong, empty and truncated entries rather than silently dropping data. */
static int read_output_quantities(const char *name, char *result,
                                  size_t capacity, int rank)
{
  FILE *in = fopen(name, "r");
  char line[4096];
  int seen = 0, line_no = 0, i;
  const char *settings[] = {
    "Output.Format", "Output.HDF5.Precision",
    "Output.HDF5.Compression", "Output.HDF5.GzipLevel",
    "Output.HDF5.OnExisting", "Output.HDF5.ChunkY",
    "Output.HDF5.ChunkZ", "Output.HDF5.BlockPoints",
    "Output.HDF5.LogPerformance"
  };
  int seen_settings[9] = {0};
  if (in == NULL) {
    fprintf(stderr,"[FLPQ rank %d] cannot reopen input for Output.Quantities\n",rank);
    return 0;
  }
  while (fgets(line, sizeof(line), in)) {
    char *start=line, *end, *sep;
    size_t len=strlen(line), value_len;
    line_no++;
    if (len == sizeof(line)-1 && line[len-1]!='\n') {
      fprintf(stderr,"[FLPQ rank %d] overlong input line %d\n",rank,line_no);
      fclose(in);return 0;
    }
    while (isspace((unsigned char)*start)) start++;
    if (*start=='#' || *start=='\0') continue;
    end=start;
    while (*end && !isspace((unsigned char)*end)) end++;
    /* Generic Inputtools reads the first occurrence; F4 forbids ambiguity. */
    for(i=0;i<9;i++){
      if((size_t)(end-start)==strlen(settings[i]) &&
         strncasecmp(start,settings[i],(size_t)(end-start))==0){
        if(seen_settings[i]++){
          fprintf(stderr,"[FLPQ rank %d] duplicate %s on line %d\n",
                  rank,settings[i],line_no);
          fclose(in);return 0;
        }
      }
    }
    if ((size_t)(end-start)!=strlen("Output.Quantities") ||
        strncasecmp(start,"Output.Quantities",(size_t)(end-start))) continue;
    if (seen++) {
      fprintf(stderr,"[FLPQ rank %d] duplicate Output.Quantities on line %d\n",
              rank,line_no);
      fclose(in);return 0;
    }
    start=end;
    while (isspace((unsigned char)*start)) start++;
    sep=strchr(start,'#');if(sep)*sep='\0';
    end=start+strlen(start);
    while(end>start && isspace((unsigned char)end[-1])) end--;
    *end='\0';
    value_len=(size_t)(end-start);
    if(value_len==0 || value_len>=capacity){
      fprintf(stderr,"[FLPQ rank %d] invalid/overlong Output.Quantities on line %d\n",
              rank,line_no);
      fclose(in);return 0;
    }
    memcpy(result,start,value_len+1);
  }
  if (ferror(in)) {
    fprintf(stderr,"[FLPQ rank %d] failed reading Output.Quantities\n",rank);
    fclose(in);return 0;
  }
  fclose(in);
  return 1;
}

void Input_std(char *file)
{
  FILE *fp,*fp_check;
  int i,j,k,itmp;
  int po=0;  /* error count */
  double r_vec[40];
  int i_vec[40],i_vec2[40];
  char *s_vec[40];
  double tmp;
  char buf[MAXBUF];
  char file_check[YOUSO10];
  int numprocs,myid;
  int numprocs1;
  int grid_vectors_unit;
  int dens_origin_unit,origin_given;

  MPI_Comm_size(MPI_COMM_WORLD1,&numprocs);
  MPI_Comm_rank(MPI_COMM_WORLD1,&myid);

  if (myid==Host_ID){  
    printf("*******************************************************\n"); 
    printf("       read the input file and initializing            \n");
    printf("*******************************************************\n\n"); 
  }

  /****************************************************
                       open a file
  ****************************************************/

  if (input_open(file)==0){
    fprintf(stderr, "[FLPQ rank %d] cannot open input file %s\n", myid, file);
    fflush(stderr);
    MPI_Abort(mpi_comm_level1, EXIT_FAILURE);
  }

  Num_DM_orb=0;
  Num_DM_spin=0;
  Num_DM_k=0;

  input_int("Num_DM_orb",&Num_DM_orb,0);
  input_int("Num_DM_spin",&Num_DM_spin,-1);
  input_int("Num_DM_k",&Num_DM_k,0);
  if(Num_DM_orb>0){
    flag_DMmu=1;
    if(Num_DM_spin==-1){
      fprintf(stderr, "[FLPQ rank %d] Num_DM_spin is required with Num_DM_orb\n", myid);
      MPI_Abort(mpi_comm_level1, EXIT_FAILURE);
    }
  }
  if(Num_DM_k>0){
    flag_DMk=1;
  }

  if (Num_DM_orb<0 || Num_DM_k<0) {
    fprintf(stderr, "[FLPQ rank %d] negative density-matrix selection\n", myid);
    MPI_Abort(mpi_comm_level1, EXIT_FAILURE);
  }

  input_logical("DMmu_range", &flag_DMmu_range,0);

  //input_logical("DM_orb", &flag_DMmu,0);
  //if(flag_DMmu==1){
  //  input_int("Num_DM_orb",&Num_DM_orb,0);
  //}
  //input_logical("DM_k", &flag_DMk,0);
  //if(flag_DMk==1){
  //  input_int("Num_DM_k",&Num_DM_k,0);
  //}
  //input_logical("DM_k_orb", &flag_DMkmu,0);
  //if(flag_DMkmu==1){
  //  input_int("Num_DM_k",&Num_DM_k,0);
  //  input_int("Num_DM_orb",&Num_DM_orb,0);
  //}

  s_vec[0]="Legacy"; s_vec[1]="Spline"; i_vec[0]=0; i_vec[1]=1;
  if(input_string2int("PAO.Radial.Method",&PAO_Radial_Method,2,s_vec,i_vec)<0) po++;
  s_vec[0]="Spherical"; s_vec[1]="Cartesian";
  if(input_string2int("PAO.Angular.Method",&PAO_Angular_Method,2,s_vec,i_vec)<0) po++;
  PAO_Margin_Explicit=input_double("PAO.Radial.Margin",&PAO_Radial_Margin,0.1);
  if(!isfinite(PAO_Radial_Margin) || PAO_Radial_Margin<0.0){fprintf(stderr,"Invalid PAO.Radial.Margin\n");po++;}
  input_string("PAO.Spline.Directory",buf,"./PAO_Spline");
  if(strlen(buf)>=sizeof(PAO_Spline_Directory)){fprintf(stderr,"PAO.Spline.Directory too long\n");po++;}
  else strcpy(PAO_Spline_Directory,buf);
  if(myid==Host_ID)printf("[FLPQ PAO] radial=%s angular=%s margin=%g%s\n",
    PAO_Radial_Method?"Spline":"Legacy",PAO_Angular_Method?"Cartesian":"Spherical",
    PAO_Radial_Margin,PAO_Radial_Method?" (ignored)":"");
  input_logical("save_memory_3d", &flag_save_memory_3d,0);
  input_logical("Output.Stress.Decomposition", &FLPQ_Output_Stress_Decomposition,0);
  input_logical("Output.Kinetic.Decomposition", &FLPQ_Output_Kinetic_Decomposition,0);
  /* HDF5 v1 is opt-in; legacy remains the default. */
  s_vec[0]="legacy"; s_vec[1]="hdf5"; s_vec[2]="both";
  i_vec[0]=0; i_vec[1]=1; i_vec[2]=2;
  if (input_string2int("Output.Format", &FLPQ_Output_Format, 3, s_vec, i_vec) < 0) po++;
  s_vec[0]="float64"; s_vec[1]="float32";
  i_vec[0]=64; i_vec[1]=32;
  if (input_string2int("Output.HDF5.Precision", &FLPQ_HDF5_Precision, 2, s_vec, i_vec) < 0) po++;
  /* input_string2int uses entry 0 as its default; gzip is the default. */
  s_vec[0]="gzip"; s_vec[1]="none";
  i_vec[0]=1; i_vec[1]=0;
  if (input_string2int("Output.HDF5.Compression", &FLPQ_HDF5_Compression, 2, s_vec, i_vec) < 0) po++;
  if (input_int("Output.HDF5.GzipLevel", &FLPQ_HDF5_GzipLevel, 4) < 0) po++;
  s_vec[0]="error"; s_vec[1]="replace";
  i_vec[0]=0; i_vec[1]=1;
  if (input_string2int("Output.HDF5.OnExisting", &FLPQ_HDF5_OnExisting, 2, s_vec, i_vec) < 0) po++;
  if (input_int("Output.HDF5.ChunkY", &FLPQ_HDF5_ChunkY, 16) < 0) po++;
  if (input_int("Output.HDF5.ChunkZ", &FLPQ_HDF5_ChunkZ, 128) < 0) po++;
  if (input_int("Output.HDF5.BlockPoints", &FLPQ_HDF5_BlockPoints, 512) < 0) po++;
  if (input_logical("Output.HDF5.LogPerformance", &FLPQ_HDF5_LogPerformance, 0) < 0) po++;
  if (FLPQ_HDF5_ChunkY<1 || FLPQ_HDF5_ChunkY>128 ||
      FLPQ_HDF5_ChunkZ<1 || FLPQ_HDF5_ChunkZ>512 ||
      FLPQ_HDF5_BlockPoints<16 || FLPQ_HDF5_BlockPoints>8192) {
    fprintf(stderr,"[FLPQ rank %d] invalid HDF5 I/O tuning: "
            "ChunkY=1..128 ChunkZ=1..512 BlockPoints=16..8192\n",myid);
    po++;
  }

  if(FLPQ_HDF5_GzipLevel<0 || FLPQ_HDF5_GzipLevel>9){
    fprintf(stderr,"[FLPQ rank %d] Output.HDF5.GzipLevel must be 0..9\n",myid);
    po++;
  }
  if(!read_output_quantities(file,FLPQ_Output_Quantities,
                             sizeof(FLPQ_Output_Quantities),myid)) po++;



  i_vec[0]=0; i_vec[1]=0; i_vec[2]=0;
  input_intv("Dens_Ngrid",3,Dens_Ngrid,i_vec);
  s_vec[0]="Volume"; s_vec[1]="Plane";
  i_vec[0]=0; i_vec[1]=1;
  if(input_string2int("Grid.Mode",&flag_grid_plane,2,s_vec,i_vec)<0) po++;

  if (flag_grid_plane){
    s_vec[0]="Vectors"; s_vec[1]="ThreePoints"; s_vec[2]="Normal"; s_vec[3]="Miller";
    for (i=0;i<4;i++) i_vec[i]=i;
    if (input_string2int("Plane.Method",&plane_method,4,s_vec,i_vec)<0) po++;
    s_vec[0]="Ang"; s_vec[1]="AU"; s_vec[2]="Fractional";
    for (i=0;i<3;i++) i_vec[i]=i;
    if (input_string2int("Plane.Unit",&plane_unit,3,s_vec,i_vec)<0) po++;
  }

  s_vec[0]="Ang"; s_vec[1]="AU"; s_vec[2]="Fractional";
  i_vec[0]=0; i_vec[1]=1; i_vec[2]=2;
  itmp=input_string2int("dens_origin.unit",&dens_origin_unit,flag_grid_plane?3:2,s_vec,i_vec);
  if (flag_grid_plane && itmp==0) dens_origin_unit=plane_unit;
  plane_origin_unit=dens_origin_unit;

  r_vec[0]=1.0e+9; r_vec[1]=1.0e+9; r_vec[2]=1.0e+9;
  origin_given=input_doublev("dens_origin",3,scf_fixed_dens_origin,r_vec);

  /* Ang to AU (fractional coordinates are resolved after reading OpenMX). */
  if (dens_origin_unit==0){
    for(i=0;i<3;i++) scf_fixed_dens_origin[i]/=BohrR;
  }

  s_vec[0]="Ang"; s_vec[1]="AU"; s_vec[2]="Fractional";
  i_vec[0]=0; i_vec[1]=1; i_vec[2]=2;
  itmp=input_string2int("Grid_vectors.Unit",&grid_vectors_unit,flag_grid_plane?3:2,s_vec,i_vec);
  if (flag_grid_plane && itmp==0) grid_vectors_unit=plane_unit;
  plane_vectors_unit=grid_vectors_unit;

  if ((fp=input_find("<Grid_vectors"))) {
    flag_grid_vec=1;
    for (i=1;i<=3;i++){
      if (fscanf(fp,"%lf %lf %lf",&grid_vec[i][1],&grid_vec[i][2],&grid_vec[i][3])!=3) po++;
    }
    if (!input_last("Grid_vectors>")){
      printf("Format error for Grid_vectors\n");
      po++;
    }
    if(grid_vectors_unit==0)
      for(i=1;i<=3;i++) for(j=1;j<=3;j++) grid_vec[i][j]/=BohrR;
  }
  else flag_grid_vec=0;

  if (flag_grid_plane && plane_method!=0){
    int plane_errors=po;
    if (flag_grid_vec || origin_given!=0){
      fprintf(stderr,"Plane.Method: do not combine generated geometry with dens_origin or Grid_vectors\n");
      po++;
    }
    if (plane_method==1){
      if ((fp=input_find("<Plane.Points"))){
        for(i=0;i<3;i++)
          if(fscanf(fp,"%lf %lf %lf",&plane_points[i][0],&plane_points[i][1],&plane_points[i][2])!=3) po++;
        if(!input_last("Plane.Points>")) po++;
      }
      else po++;
      for(i=0;i<3;i++) for(j=0;j<3;j++)
        if(!isfinite(plane_points[i][j])) po++;
    }
    else {
      r_vec[0]=r_vec[1]=r_vec[2]=NAN;
      if(input_doublev("Plane.Center",3,plane_center,r_vec)!=1) po++;
      if(input_doublev("Plane.Size",2,plane_size,r_vec)!=1) po++;
      for(i=0;i<3;i++) if(!isfinite(plane_center[i])) po++;
      for(i=0;i<2;i++) if(!isfinite(plane_size[i]) || plane_size[i]<=0.0) po++;
      s_vec[0]="Ang"; s_vec[1]="AU"; i_vec[0]=0; i_vec[1]=1;
      itmp=input_string2int("Plane.Size.Unit",&plane_size_unit,2,s_vec,i_vec);
      if(itmp<0) po++;
      if(itmp==0) plane_size_unit=(plane_unit==1?1:0);
      input_double("Plane.Rotation",&plane_rotation,0.0);
      if(!isfinite(plane_rotation)) po++;
      if(plane_method==2){
        if(input_doublev("Plane.Normal",3,plane_normal,r_vec)!=1) po++;
      }
      else {
        if(input_doublev("Plane.Miller",3,plane_normal,r_vec)!=1) po++;
        for(i=0;i<3;i++)
          if(!isfinite(plane_normal[i]) || floor(plane_normal[i])!=plane_normal[i] ||
             fabs(plane_normal[i])>2147483647.0) po++;
      }
      for(i=0;i<3;i++) if(!isfinite(plane_normal[i])) po++;
      if(plane_normal[0]==0.0 && plane_normal[1]==0.0 && plane_normal[2]==0.0) po++;
    }
    if(po>plane_errors)
      fprintf(stderr,"Invalid Plane.Method geometry: check Plane.Points or Plane.Center, Plane.Size, Plane.Normal/Miller and Plane.Rotation\n");
  }

  if (flag_grid_plane){
    if (Dens_Ngrid[0]<2 || Dens_Ngrid[1]<2 || Dens_Ngrid[2]!=1 ||
        flag_save_memory_3d || FLPQ_Output_Format!=0){
      fprintf(stderr,"Grid.Mode Plane requires Nu Nv 1 (Nu,Nv>=2), save_memory_3d off and Output.Format legacy\n");
      po++;
    }
    if (plane_method==0){
      if(!flag_grid_vec || origin_given!=1){
        fprintf(stderr,"Plane.Method Vectors requires dens_origin and Grid_vectors\n");
        po++;
      }
      for(i=0;i<3;i++) if(!isfinite(scf_fixed_dens_origin[i])) po++;
    }
  }
  input_close();

  if (po>0 || input_errorCount()>0) {
    fprintf(stderr, "[FLPQ rank %d] errors in input file %s\n", myid, file);
    MPI_Abort(mpi_comm_level1, EXIT_FAILURE);
  } 

  /****************************************************
                   print out to std
  ****************************************************/

  if (myid==Host_ID){  
    printf("\n\n<Input_std>  Your input file was normally read.\n");
  }

}



