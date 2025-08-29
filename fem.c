#include <stdio.h>
#include<stdlib.h>
#include<string.h>
#include <math.h>
#include <time.h>
#define M_PI 3.14159265358979323846



#define MAX_ITER 10000
#define TOL 1e-9

// Function to perform matrix-vector multiplication: y = T*x
void matvec_mult(double** T, double* x, double* y, int n) {
    for (int i = 0; i < n; i++) {
        y[i] = 0.0;
        for (int j = 0; j < n; j++) {
            y[i] += T[i][j] * x[j];
        }
    }
}

// Function to normalize a vector
void normalize(double* y, int n) {
    double norm = 0.0;
    for (int i = 0; i < n; i++) {
        norm += y[i] * y[i];
    }
    norm = sqrt(norm);
    if (norm > 1e-12) {
        for (int i = 0; i < n; i++) {
            y[i] /= norm;
        }
    }
}

// Function to calculate the spectral radius of a matrix T
double spectral_radius(double** T, int n) {
    double* x = (double*)malloc(n * sizeof(double));
    double* y = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        x[i] = 1.0; // Initial guess for eigenvector
    }
    double lambda_old = 0.0, lambda_new = 0.0;

    for (int iter = 0; iter < MAX_ITER; iter++) {
        matvec_mult(T, x, y, n); // y = T*x
        
        // Rayleigh quotient to estimate eigenvalue
        double denom = 0.0;
        for (int i = 0; i < n; i++) {
            denom += x[i] * x[i];
        }
        if (denom == 0.0) {
            free(x);
            free(y);
            return 0.0;
        }
        lambda_new = 0.0;
        for (int i = 0; i < n; i++) {
            lambda_new += x[i] * y[i];
        }
        lambda_new /= denom;

        normalize(y, n); // Normalize y to get new x
        for (int i = 0; i < n; i++) {
            x[i] = y[i];
        }

        if (fabs(lambda_new - lambda_old) < TOL) {
            break;
        }
        lambda_old = lambda_new;
    }
    free(x);
    free(y);
    return fabs(lambda_new);
}

void quad1 (double *p, double *w,int ngl)
{
  if(ngl==1)
  {
    p[ngl-1]=0;w[ngl-1]=2;
  }
if(ngl==2)
{
  p[0]=-0.577350269189625765;
  p[1]=-p[0];
  w[0]=1.0;
  w[1]=w[0];
}
if(ngl==3)
{
  p[0]=0.774596669241483;
  p[1]=0;
  w[0]=0.5555555555555556;
  p[2]=-p[0];
  w[1]=0.8888888888888889;
  w[2]=w[1];
}
if (ngl==4)
{
  p[0]=-0.861136311594053;
    p[1]=-0.339981043584856;
    p[2]=-p[1];
    p[3]=-p[0];
    w[0]=0.347854845137454;
    w[1]=0.652145154862546;
    w[2]=w[1];
    w[3]=w[0];

}
}


void shapefn (double rvalue, double svalue, double *shape, double * dhdr, double *dhds)
{
//  printf("r %lf   s %lf\n",rvalue,svalue );
  shape[0]=0.25*(1-rvalue)*(1-svalue);
  shape[1]=0.25*(1+rvalue)*(1-svalue);
  shape[2]=0.25*(1+rvalue)*(1+svalue);
  shape[3]=0.25*(1-rvalue)*(1+svalue);
  int i,j;

//  printf("shape  %lf\n",shape[i] );

  dhdr[0]=  -0.25*(1-svalue);
 dhdr[1]=  0.25*(1-svalue);
 dhdr[2]=   0.25*(1+svalue);
 dhdr[3]=   -0.25*(1+svalue);

 dhds[0]=-0.25*(1-rvalue);
dhds[1]=-0.25*(1+rvalue);
dhds[2]=0.25*(1+rvalue);
dhds[3]=0.25*(1-rvalue);


/*
for(i=0;i<2;i++)
{
  for(j=0;j<2;j++)
  printf("dhdr[%d][%d] %lf",i,j,dhdr[2*i+j] );
}printf("\n" );
*/
/*
for(i=0;i<2;i++)
{
  for(j=0;j<2;j++)
  printf("dhds[%d][%d] %lf",i,j,dhds[2*i+j] );
}printf("\n" );

for(i=0;i<2;i++)
{
  for(j=0;j<2;j++)
  printf("dhdr[%d][%d] %lf",i,j,dhdr[2*i+j] );
}printf("\n" );*/
}
void jacobi(double * jacobian, int nnel,int n, double *dhdr, double*dhds,double*xcoord, double *ycoord )
{
  int i,j;
  for(i=0;i<n;i++)
  for(j=0;j<n;j++)
  jacobian[n*i+j]=0;

for(i=0;i<nnel;i++)
{//printf("dhdr %lf   xc %lf\n",dhdr[i],xcoord[i] );
  jacobian[0]+=(dhdr[i]*xcoord[i]);//printf("J0= %lf= dhdr[%d]=%lf * xcord[%d]=%lf\n",jacobian[0],i, dhdr[i],i,xcoord[i] );
  jacobian[1]+=(dhdr[i]*ycoord[i]);//printf("J1= %lf= dhdr[%d]=%lf * ycord[%d]=%lf\n",jacobian[1],i, dhdr[i],i,ycoord[i] );
  jacobian[2]+=(dhds[i]*xcoord[i]);//printf("J2= %lf= dhds[%d]=%lf * xcord[%d]=%lf\n",jacobian[2],i, dhds[i],i,xcoord[i] );
  jacobian[3]+=(dhds[i]*ycoord[i]);//printf("J3= %lf= dhds[%d]=%lf * ycord[%d]=%lf\n",jacobian[3],i, dhds[i],i,ycoord[i] );

}


}
/*
double det (double *kk, int n)
{
  int i,j,k; double ratio;  double a[n][n];

  for(i = 0; i < n; i++)
       for(j = 0; j < n; j++)
       a[i][j]=kk[n*i+j];

  for(i = 0; i < n; i++){
       for(j = 0; j < n; j++){
           if(j>i){
               ratio = a[j][i]/a[i][i];
               for(k = 0; k < n; k++){
                   a[j][k] -= ratio * a[i][k];
               }
           }
       }
     }
     double detj;
     detj=1;
     for(i=0;i<n;i++)
     detj *= a[i][i];
     return detj;
   }
*/


double det(double *a, int n)
{
  double detj;int i,j;
/*  for(i=0;i<n;i++)
{  for(j=0;j<n;j++)
  printf("a %lf",a[n*i+j] );
  printf("\n" );
}
*/
  detj=(a[0]*a[3])-(a[1]*a[2]);
  //printf("detj %lf\n",detj );
  return detj;
}


void invert(double*a, int n,double det, double *ai)
{

  double adj[n][n];int i,j;
adj[0][0]=a[3];
adj[0][1]=-a[1];
adj[1][0]=-a[2];
adj[1][1]=a[0];


  for(i=0;i<n;i++)
{  for(j=0;j<n;j++)
  {

    ai[n*i+j]=(adj[i][j]/det);

  }
}
//printf("det  %lf\n",det );
/*
for(i=0;i<n;i++)
{  for(j=0;j<n;j++)
printf("a[%d][%d] %lf",i,j,a[n*i+j] );
printf("\n" );
}printf("\n" );

for(i=0;i<n;i++)
{  for(j=0;j<n;j++)
printf("ai[%d][%d] %lf",i,j,ai[n*i+j] );
printf("\n" );
}printf("\n" );
*/
}

/*void invert(double *a,int n, double det, double *aa);
{
  double adjoint[n][n];int i,j,k; double cof;
  if(det==0)
  {return;}
for(i=0;i<n;i++)
{
  for(j=0;j<n;j++)
  {
    for(k=0;k<n;k++)
  }
}
}
*/

void derivshape(double *dhdx,double *dhdy,int n,int nnel,double *dhdr,double *dhds,double *jinv)
{
  int i;
  for(i=0;i<nnel;i++)
  {
    //printf("jinv  %lf\n",jinv[1] );
    dhdx[i]=jinv[n*0+0]*dhdr[i]+jinv[n*0+1]*dhds[i];
    dhdy[i]=jinv[n*1+0]*dhdr[i]+jinv[n*1+1]*dhds[i];
  }
}

void bmat(double *be,int nnel,int n, double *dhdx,double *dhdy)
{
  // here not parametrized!!
  int i,j;
  for(i=0;i<n;i++)
  {
    for(j=0;j<nnel;j++)
    {
      if(i==0)
      {

        be[nnel*i+j]=dhdx[j];
      }
      if(i==1)
      {
        be[nnel*i+j]=dhdy[j];
      }
    }
  }
}

void btdb(double*kb, double *be, double wtx, double wty, double detj,int n, int nnel)
{
  int i,j,k; double res[nnel][nnel]; double bet[nnel][n];
  for(i=0;i<nnel;i++)
  {
    for(j=0;j<n;j++)
    {
      bet[i][j]=be[nnel*j+i];

}
  }
//  printf("detj %lf\n",detj );
  for(i=0;i<nnel;i++)
    for(j=0;j<nnel;j++)
    res[i][j]=0;

  for(i=0;i<nnel;i++)
  {
    for(j=0;j<nnel;j++)
    {

     for(k=0;k<n;k++)
      {
        res[i][j]+=(bet[i][k]*be[nnel*k+j]);

      }//printf("res[%d][%d]  = %lf",i,j,res[i][j] );
    }//printf("\n" );
  }//printf("\n" );

/*  for(i=0;i<nnel;i++)
    {  for(j=0;j<nnel;j++)
      printf("kbefore[%d][%d] %lf",i,j,kb[nnel*i+j] );
      printf("\n" );
    }printf("\n" );
*/
  for(i=0;i<nnel;i++)
    {
      for(j=0;j<nnel;j++)
  {

    kb[nnel*i+j]+=((res[i][j])*wtx*wty*detj);

  //  printf("kb[%d][%d] =  %lf",i,j,kb[nnel*i+j] );
}//printf("\n" );
}
}



void quad2(int nglx,int ngly,int mnode,int ngl, double * gqp, double *gqw )
{
  double px[nglx];double py[ngly];
  double wx[nglx];double wy[ngly];int i;
  for(i=0;i<nglx;i++)
  wx[i]=0;px[i]=0;
  for(i=0;i<ngly;i++)
  wy[i]=0;py[i]=0;
quad1(px,wx,nglx);
quad1(py,wy,ngly);
for(i=0;i<nglx;i++)
{
gqp[mnode*i+0]=px[i];
gqw[mnode*i+0]=wx[i];
}
for(i=0;i<ngly;i++)
{
gqp[mnode*i+1]=py[i];
gqw[mnode*i+1]=wy[i];
}

}

//stiffmatgen(nnel,sysdof,iel,nel,nd,p,K);

void stiffmatgen(int n,int N, int iel, int nel, int *nd, double* k, double * K )
{
  int i,j;
  for(i=0;i<n;i++)
  {
    for(j=0;j<n;j++)
  {
    K[N*(nd[i]-1)+(nd[j]-1)]+=k[n*i+j];
  // printf("K[%d] [%d] = %lf  k %lf ",(nd[i]-1),(nd[j]-1),  K[N*(nd[i]-1)+(nd[j]-1)],k[n*i+j]);
}//printf("\n" );
}
}

void applycond (double *k, double *f,int n,int m, int * bcdof, double * bcval )
{
  int i,j,a;
  for(i=0;i<n;i++)
  {
    a=bcdof[i]-1;
  for(j=0;j<m;j++)
  {
    k[a*m+j]=0;
  }
  k[a*m+a]=1;
  f[a]=bcval[i];

}
}

void jacobi_solver(double *K, double *F, double *U, int sysdof, int max_iter, double tol){
    double *U_old = (double *)malloc(sysdof * sizeof(double));
    int iter, i, j;
    double diff, sigma;

    // Initial guess: zero
    for (i = 0; i < sysdof; i++)
        U[i] = 0.0;

    for (iter = 0; iter < max_iter; iter++) {
        for (i = 0; i < sysdof; i++)
            U_old[i] = U[i]; // store old values

        diff = 0.0;
        for (i = 0; i < sysdof; i++) {
            sigma = 0.0;
            for (j = 0; j < sysdof; j++) {
                if (j != i)
                    sigma += K[sysdof * i + j] * U_old[j];
            }
            if (K[sysdof * i + i] == 0) {
                printf("Zero diagonal entry in Jacobi. Aborting.\n");
                free(U_old);
                return;
            }
            U[i] = (F[i] - sigma) / K[sysdof * i + i];
            if (fabs(U[i] - U_old[i]) > diff)
                diff = fabs(U[i] - U_old[i]);
        }

        if (diff < tol)
            break;
    }

    printf("Jacobi completed in %d iterations, final diff = %g\n", iter + 1, diff);
    free(U_old);
}

void gauss_seidel_solver(double *K, double *F, double *U, int sysdof, int max_iter, double tol) {
    int iter, i, j;
    double diff, sigma, old_u;

    // Initial guess: zero
    for (i = 0; i < sysdof; i++)
        U[i] = 0.0;

    for (iter = 0; iter < max_iter; iter++) {
        diff = 0.0;

        for (i = 0; i < sysdof; i++) {
            sigma = 0.0;

            // Use updated values of U for j < i, old values for j > i
            for (j = 0; j < i; j++)
                sigma += K[sysdof * i + j] * U[j];
            for (j = i + 1; j < sysdof; j++)
                sigma += K[sysdof * i + j] * U[j];

            if (K[sysdof * i + i] == 0) {
                printf("Zero diagonal entry in Gauss-Seidel. Aborting.\n");
                return;
            }

            old_u = U[i];
            U[i] = (F[i] - sigma) / K[sysdof * i + i];

            if (fabs(U[i] - old_u) > diff)
                diff = fabs(U[i] - old_u);
        }

        if (diff < tol)
            break;
    }

    printf("Gauss-Seidel completed in %d iterations, final diff = %g\n", iter + 1, diff);
}

void sor_solver(double *K, double *F, double *U, int sysdof, int max_iter, double tol, double omega) {
    int iter, i, j;
    double diff, sigma, old_u;

    // Initial guess: zero
    for (i = 0; i < sysdof; i++)
        U[i] = 0.0;

    for (iter = 0; iter < max_iter; iter++) {
        diff = 0.0;

        for (i = 0; i < sysdof; i++) {
            sigma = 0.0;

            // Sum of K[i,j] * U[j] excluding j=i
            for (j = 0; j < i; j++)
                sigma += K[sysdof * i + j] * U[j];      // Using updated values
            for (j = i + 1; j < sysdof; j++)
                sigma += K[sysdof * i + j] * U[j];      // Using previous iteration values

            if (K[sysdof * i + i] == 0) {
                printf("Zero diagonal entry in SOR. Aborting.\n");
                return;
            }

            old_u = U[i];
            // SOR update formula
            U[i] = (1 - omega) * old_u + (omega / K[sysdof * i + i]) * (F[i] - sigma);

            if (fabs(U[i] - old_u) > diff)
                diff = fabs(U[i] - old_u);
        }

        if (diff < tol)
            break;
    }

    printf("SOR completed in %d iterations, final diff = %g\n", iter + 1, diff);
}

// Function to generate the SOR iteration matrix TSOR
// TSOR = (D + w*L)^-1 * ((1-w)D - w*U)
double** get_sor_matrix(double* K, int n, double omega) {
    double** TSOR = (double**)malloc(n * sizeof(double*));
    double** DL_w = (double**)malloc(n * sizeof(double*));
    double** RHS = (double**)malloc(n * sizeof(double*));

    for (int i = 0; i < n; i++) {
        TSOR[i] = (double*)malloc(n * sizeof(double));
        DL_w[i] = (double*)malloc(n * sizeof(double));
        RHS[i] = (double*)malloc(n * sizeof(double));
    }

    // Construct (D + w*L) matrix
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i > j) {
                DL_w[i][j] = omega * K[n * i + j]; // w*L
            } else if (i == j) {
                DL_w[i][j] = K[n * i + j]; // D
            } else {
                DL_w[i][j] = 0.0;
            }
        }
    }

    // Construct ((1-w)D - w*U) matrix
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) {
                RHS[i][j] = (1 - omega) * K[n * i + j]; // (1-w)D
            } else if (i < j) {
                RHS[i][j] = -omega * K[n * i + j]; // -w*U
            } else {
                RHS[i][j] = 0.0;
            }
        }
    }

    // Invert (D + w*L). Similar to the GS inversion, this is a simplified example.
    double** DL_w_inv = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        DL_w_inv[i] = (double*)malloc(n * sizeof(double));
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            DL_w_inv[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int i = 0; i < n; i++) {
        double diag_val = DL_w[i][i];
        if (fabs(diag_val) < 1e-12) {
            printf("Zero diagonal entry. Cannot invert D+wL.\n");
            return NULL;
        }
        for (int j = 0; j <= i; j++) {
            double sum = 0.0;
            for (int k = 0; k < i; k++) {
                sum += DL_w[i][k] * DL_w_inv[k][j];
            }
            DL_w_inv[i][j] = (DL_w_inv[i][j] - sum) / diag_val;
        }
    }

    // Calculate TSOR = DL_w_inv * RHS
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            TSOR[i][j] = 0.0;
            for (int k = 0; k < n; k++) {
                TSOR[i][j] += DL_w_inv[i][k] * RHS[k][j];
            }
        }
    }

    // Free temporary matrices
    for (int i = 0; i < n; i++) {
        free(DL_w[i]);
        free(RHS[i]);
        free(DL_w_inv[i]);
    }
    free(DL_w);
    free(RHS);
    free(DL_w_inv);

    return TSOR;
}

// Function to generate the Gauss-Seidel iteration matrix TGS
// TGS = -(D + L)^-1 * U
double** get_gauss_seidel_matrix(double* K, int n) {
    double** TGS = (double**)malloc(n * sizeof(double*));
    double** DL = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        TGS[i] = (double*)malloc(n * sizeof(double));
        DL[i] = (double*)malloc(n * sizeof(double));
    }

    // Construct D+L matrix
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i >= j) {
                DL[i][j] = K[n * i + j];
            } else {
                DL[i][j] = 0.0;
            }
        }
    }

    // Invert D+L. This part is a simplified C-code example; a proper solver should be used for large matrices.
    // For a lower triangular matrix, a forward substitution approach is efficient.
    double** DL_inv = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        DL_inv[i] = (double*)malloc(n * sizeof(double));
    }

    // Identity matrix initially
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            DL_inv[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    // Forward substitution to invert DL
    for (int i = 0; i < n; i++) {
        double diag_val = DL[i][i];
        if (fabs(diag_val) < 1e-12) {
            printf("Zero diagonal entry. Cannot invert D+L.\n");
            return NULL;
        }
        for (int j = 0; j <= i; j++) {
            double sum = 0.0;
            for (int k = 0; k < i; k++) {
                sum += DL[i][k] * DL_inv[k][j];
            }
            DL_inv[i][j] = (DL_inv[i][j] - sum) / diag_val;
        }
    }

    // Construct U matrix
    double** U = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        U[i] = (double*)malloc(n * sizeof(double));
        for (int j = 0; j < n; j++) {
            U[i][j] = (i < j) ? K[n * i + j] : 0.0;
        }
    }

    // Calculate TGS = -DL_inv * U
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            TGS[i][j] = 0.0;
            for (int k = 0; k < n; k++) {
                TGS[i][j] -= DL_inv[i][k] * U[k][j];
            }
        }
    }

    // Free temporary matrices
    for (int i = 0; i < n; i++) {
        free(DL[i]);
        free(DL_inv[i]);
        free(U[i]);
    }
    free(DL);
    free(DL_inv);
    free(U);

    return TGS;
}

// Function to generate the Jacobi iteration matrix TJ
// TJ = -D^-1 * (L + U)
double** get_jacobi_matrix(double* K, int n) {
    double** TJ = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        TJ[i] = (double*)malloc(n * sizeof(double));
    }
    for (int i = 0; i < n; i++) {
        double diag_inv = 1.0 / K[n * i + i];
        for (int j = 0; j < n; j++) {
            if (i == j) {
                TJ[i][j] = 0.0;
            } else {
                TJ[i][j] = -K[n * i + j] * diag_inv;
            }
        }
    }
    return TJ;
}

void main()
{

  int i,j,k,nnode,mnode,nel,mel;
  double *coord;
  int *elem;
  k=0;i=0;j=0;
  FILE *f1;FILE *f3;
  FILE *f2;FILE *f4;
  f1=fopen("nodeinfo.txt","r");
  if(f1==NULL)
  {
    printf("failed to open nodeinfo matrix\n" );
    exit;
  }
  else
  printf("succesfully opened nodeinfo matrix\n" );
   while(!feof(f1)&&k<2)
   {
     if(k==0)
    {
     fscanf(f1, "%d",&nnode);
     k++;
   }

     if(k==1)
     {
       fscanf(f1,"%d",&mnode);
       k++;
     }
   }
fclose(f1);

k=0;
f2=fopen("eleminfo.txt","r");
if(f2==NULL)
{
  printf("failed to open eleminfo matrix\n" );
  exit;
}
else
printf("succesfully opened eleminfo matrix\n" );
 while(!feof(f2)&&k<2)
 {
   if(k==0)
  {
   fscanf(f2, "%d",&nel);
   k++;
 }

   if(k==1)
   {
     fscanf(f2,"%d",&mel);
     k++;
   }
 }
k=0;fclose(f2);
coord=(double*)malloc(nnode*mnode*sizeof(double));
elem=(int*)malloc(nel*mel*sizeof(int));
f3=fopen("unstrucquad_75_nodes.txt","r");
if(f3==NULL)
{
  printf("failed to open unstrucquad_75_nodes \n" );
  exit;
}
else
printf("succesfully opened unstrucquad_75_nodes \n" );
while(!feof(f3))
{
  for(i=0;i<nnode;i++)
  {
    for(j=0;j<mnode;j++)
    {
      fscanf(f3, "%lf",&coord[mnode*i+j]);
    }

}
}
fclose(f3);
for(i=0;i<nnode;i++)
{
  for(j=0;j<mnode;j++)
  printf("%lf ",coord[mnode*i+j] );
  printf("\n" );
}

f4=fopen("unstrucquad_75_elements.txt","r");
if(f4==NULL)
{
  printf("failed to open unstrucquad_75_elements \n" );
  exit;
}
else
printf("succesfully opened unstrucquad_75_elements \n" );
while(!feof(f4))
{
  for(i=0;i<nel;i++)
  {
    for(j=0;j<mel;j++)
    {
      fscanf(f4, "%d",&elem[mel*i+j]);
    }

}
}
fclose(f4);
for(i=0;i<nel;i++)
{
  for(j=0;j<mel;j++)
  printf("%d ",elem[mel*i+j] );
  printf("\n" );
}
int nnel=4;int m,l;
int ngqx,ngqy; int ngl;
ngqx=2;ngqy=2;
if(ngqx>ngqy)
ngl=ngqx;
else
ngl=ngqy;
int dofpernode=1;int nbc;int s;
int tst=0;
for(i=0;i<nnode;i++)
{
  if(coord[mnode*i+0]==0&&coord[mnode*i+1]!=0&&coord[mnode*i+1]!=1)
  {
    tst++;
  }
  if(coord[mnode*i+0]==1&&coord[mnode*i+1]!=0&&coord[mnode*i+1]!=1)
  {
    tst++;
  }
  if(coord[mnode*i+1]==0)
  {
    tst++;
  }
  if(coord[mnode*i+1]==1)
  {

    tst++;
  }
}
//printf("test %d",tst);

nbc=tst;
double*gqw; double*gqp;double*ycoord;double*xcoord; int quadp; int totdof;
quadp=4;
int *nd; double *be;double *shape; double *dhdr; double * dhds;
double *jacobian; double * jinv; double *temp;double *dhdx;double *dhdy;
totdof=nnel*1; double *p; double *K;int *bcnode; double *bcval;
double *F;int iel;double qx,qy,wtx,wty,detj;
 int sysdof=nnode*dofpernode;
gqw=(double*)malloc(ngl*mnode*sizeof(double));
gqp=(double*)malloc(ngl*mnode*sizeof(double));
nd=(int*)malloc(nnel*sizeof(int));
xcoord=(double*)malloc(nnel*sizeof(double));
ycoord=(double*)malloc(nnel*sizeof(double));
shape=(double*)malloc(nnel*sizeof(double));
dhdr=(double*)malloc(nnel*sizeof(double));
dhds=(double*)malloc(nnel*sizeof(double));
jacobian=(double*)malloc(mnode*mnode*sizeof(double));
jinv=(double*)malloc(mnode*mnode*sizeof(double));
temp=(double*)malloc(mnode*mnode*sizeof(double));
dhdx=(double*)malloc(nnel*sizeof(double));
dhdy=(double*)malloc(nnel*sizeof(double));
//NOT PARAMETRIZED!!
be=(double*)malloc(4*2*sizeof(double));
p=(double*)malloc(nnel*nnel*sizeof(double));
K=(double*)malloc(sysdof*sysdof*sizeof(double));
bcnode=(int*)malloc(nbc*sizeof(int));
bcval=(double*)malloc(nbc*sizeof(double));
F=(double*)malloc(sysdof*sizeof(double));
//boundary cond
for(i=0;i<nbc;i++)
  {
    bcnode[k]=i+1;
    bcval[k]=0;
  }
k=0;
for(i=0;i<nnode;i++)
{
  // left boundary (x=0)
  if(coord[mnode*i+0]==0&&coord[mnode*i+1]!=0&&coord[mnode*i+1]!=1)
  {
    bcnode[k]=i+1;
    bcval[k]=0;
    k++;
  }

  // right boundary (x=1)
  if(coord[mnode*i+0]==1&&coord[mnode*i+1]!=0&&coord[mnode*i+1]!=1)
  {
    bcnode[k]=i+1;
    bcval[k]=sin(M_PI*coord[mnode*i+1]);
    k++;
  }

  // bottom boundary (y=0)
  if(coord[mnode*i+1]==0)
  {
    bcnode[k]=i+1;
    bcval[k]=0;
    k++;
  }

  // top boundary (y=1)
  if(coord[mnode*i+1]==1)
  {
    bcnode[k]=i+1;
    bcval[k]=0;
    k++;
  }
}

//printf("\n k  %d, nbc   %d",k,nbc );
k=0;i=0;iel=0;
for(i=0;i<sysdof;i++)
{F[i]=0;
  for(j=0;j<sysdof;j++)
{
  K[sysdof*i+j]=0;
  //printf("sys  %d\n",sysdof*i+j );
}
}
for(i=0;i<nnel;i++)
for(j=0;j<mnode;j++)
be[mnode*i+j]=0;
quad2(ngqx,ngqy,mnode,ngl,gqp,gqw);

/*
for(i=0;i<ngqx;i++)
{
  for(j=0;j<mnode;j++)
//  gqp[mnode*i+j]=gqp[mnode*j+i];
  //printf("point[%d][%d] %lf   weight[%d][%d] %lf\n",i,j,gqp[mnode*i+j],i,j,gqw[mnode*i+j] );
}
*/

for(iel=0;iel<nel;iel++)
{
  for(i=0;i<nnel;i++)
{//printf("iel = %d\n",iel );

//printf("i  %d\n",i );
  nd[i]=elem[mel*iel+i];
  //printf("nd  %d\n",nd[i] );
  xcoord[i]=coord[(mnode*(nd[i]-1))+0];
  ycoord[i]=coord[(mnode*(nd[i]-1))+1];
//  printf("xcoord = %lf  ycoord %lf \n",xcoord[i],ycoord[i] );
}
for(i=0;i<nnel;i++)
for(j=0;j<nnel;j++)
p[nnel*i+j]=0;
for(i=0;i<ngqx;i++)
{
  qx=gqp[mnode*i+0];
  wtx=gqw[mnode*i+0];
for(j=0;j<ngqy;j++)
{
  qy=gqp[mnode*j+1];
  wty=gqw[mnode*j+1];
//  printf("wy %lf qy %lf\n",wty,qy );
  shapefn(qx,qy,shape,dhdr,dhds);
/*  for(k=0;k<mnode;k++)
    {for(m=0;m<mnode;m++)
      printf("shape %lf",shape[mnode*k+m] );
      printf("\n" );
}
*/
  jacobi(jacobian,nnel,mnode,dhdr,dhds,xcoord,ycoord);
  /*
  for(k=0;k<mnode;k++)
    {for(m=0;m<mnode;m++)
      printf("J %lf",jacobian[mnode*k+m] );
      printf("\n" );
}*/

  /*
for(i=0;i<4;i++)
  printf("dhds[%d] %lf\n",i,dhds[i] );
for(i=0;i<4;i++)
  printf("dhdr[%d] %lf\n",i,dhdr[i] );

*/
  detj=det(jacobian,mnode);
//printf("%lf\n",detj );
invert(jacobian,mnode,detj,jinv);
/*for(k=0;k<mnode;k++)
  {
    for(m=0;m<mnode;m++)
    printf("%lf",jinv[mnode*i+j] );
    printf("\n" );
  }
  */
derivshape(dhdx,dhdy,mnode,nnel,dhdr,dhds,jinv);
bmat(be,nnel,mnode,dhdx,dhdy);
/*
for(k=0;k<mnode;k++)
  {for(m=0;m<nnel;m++)
  printf("be %lf ",be[nnel*k+m] );
  printf("\n" );
}
*/

btdb(p,be,wtx,wty,detj,mnode,nnel);
/*
for(k=0;k<nnel;k++)
  {for(m=0;m<nnel;m++)
  printf(" %lf ",p[mnode*k+m] );
  printf("\n" );
}  printf("\n" );
*/
}
}
stiffmatgen(nnel,sysdof,iel,nel,nd,p,K);

}
applycond(K,F,nbc,sysdof,bcnode,bcval);
printf(" \n n = %d\n",sysdof );

// Add these lines to your main() function after the `applycond` call

// Calculate Spectral Radius and Convergence Rates
printf("\n--- Spectral Radius and Convergence Rate Analysis ---\n");

// 1. Jacobi
double** TJ = get_jacobi_matrix(K, sysdof);
if (TJ) {
    double rho_J = spectral_radius(TJ, sysdof);
    double rate_J = -log(rho_J);
    printf("Jacobi Spectral Radius: %.6f\n", rho_J);
    printf("Jacobi Convergence Rate: %.6f\n", rate_J);
    for (int i = 0; i < sysdof; i++) free(TJ[i]);
    free(TJ);
} else {
    printf("Could not calculate Jacobi spectral radius.\n");
}

// 2. Gauss-Seidel
double** TGS = get_gauss_seidel_matrix(K, sysdof);
if (TGS) {
    double rho_GS = spectral_radius(TGS, sysdof);
    double rate_GS = -log(rho_GS);
    printf("Gauss-Seidel Spectral Radius: %.6f\n", rho_GS);
    printf("Gauss-Seidel Convergence Rate: %.6f\n", rate_GS);
    for (int i = 0; i < sysdof; i++) free(TGS[i]);
    free(TGS);
} else {
    printf("Could not calculate Gauss-Seidel spectral radius.\n");
}

// 3. SOR
double omega_sor = 1.40; // Use the same omega from your sor_solver
double** TSOR = get_sor_matrix(K, sysdof, omega_sor);
if (TSOR) {
    double rho_SOR = spectral_radius(TSOR, sysdof);
    double rate_SOR = -log(rho_SOR);
    printf("SOR (omega=%.2f) Spectral Radius: %.6f\n", omega_sor, rho_SOR);
    printf("SOR (omega=%.2f) Convergence Rate: %.6f\n", omega_sor, rate_SOR);
    for (int i = 0; i < sysdof; i++) free(TSOR[i]);
    free(TSOR);
} else {
    printf("Could not calculate SOR spectral radius.\n");
}

printf("----------------------------------------------------\n");

// Jacobi Iterative Solver 
double *U = (double *)malloc(sysdof * sizeof(double));
jacobi_solver(K, F, U, sysdof, 10000, 1e-8);

FILE *o5 = fopen("Uvec.txt", "w");
for (k = 0; k < sysdof; k++) {
    fprintf(o5, "%lf\n", U[k]);
}
fclose(o5);
free(U);

// Gauss-Seidel Interative Solver
double *U_GS = (double *)malloc(sysdof * sizeof(double));
gauss_seidel_solver(K, F, U_GS, sysdof, 10000, 1e-8);

FILE *o6 = fopen("Uvec_GS.txt", "w");
for (int k = 0; k < sysdof; k++) {
    fprintf(o6, "%lf\n", U_GS[k]);
}
fclose(o6);
free(U_GS);

// SOR Iterative Solver 
double *U_SOR = (double *)malloc(sysdof * sizeof(double));
double omega = 1.40; // relaxation factor
sor_solver(K, F, U_SOR, sysdof, 10000, 1e-8, omega);

FILE *o7 = fopen("Uvec_SOR.txt", "w");
for (int k = 0; k < sysdof; k++) {
    fprintf(o7, "%lf\n", U_SOR[k]);
}
fclose(o7);
free(U_SOR);


/*for(k=0;k<sysdof;k++)
{for(m=0;m<sysdof;m++)
{
  printf("%lf ",K[sysdof*k+m] );
}
printf("    %lf\n",F[k] );
printf("\n" );
}
*/
FILE *o1,*o2,*o3,*o4;
o1=fopen("kinfo.txt","w");
fprintf(o1, "%d\n",sysdof );
fclose(o1);
o2=fopen("Kmat.txt","w");
for(k=0;k<sysdof;k++)
{
  for(m=0;m<sysdof;m++)
  fprintf(o2, "%lf\n",K[sysdof*k+m] );
}
fclose(o2);
o3=fopen("Fvec.txt","w");
for(k=0;k<sysdof;k++)
fprintf(o3, "%lf\n",F[k] );
fclose(o3);



free(coord);
free (xcoord);
free (ycoord);
free(nd);
free(elem);
free(gqp);
free(gqw);

free(dhds);
free(dhdr);
free(shape);
free(jacobian);
free(jinv);

free(temp);
free(dhdx);
free(dhdy);
free(K);
free(F);
free(bcnode);
free(bcval);
free(p);

free(be);

}