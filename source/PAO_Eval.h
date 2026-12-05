#ifndef FLPQ_PAO_EVAL_H
#define FLPQ_PAO_EVAL_H
extern int PAO_Radial_Method, PAO_Angular_Method, PAO_Margin_Explicit;
extern double PAO_Radial_Margin;
extern char PAO_Spline_Directory[500];
void PAO_Init(void);
void PAO_Free(void);
void PAO_Radial_Spline(int wan,int l,int mul,double r,double out[3]);
void PAO_Cartesian(int wan,int atom,double x,double y,double z,double **out);
void PAO_Contract_New(int atom,double x,double y,double z,double **out);
#endif
