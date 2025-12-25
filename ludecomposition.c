//Solving linear equations with LU decomposition

#include<stdio.h>
#include<stdlib.h>


 // In this function we decompose A(original matrix) matrix into L(lowertriangular) and U(uppertriangular)
 // and n(size of matrix)
 //In this method we assume that diagonal elements if L are 1(L[i][i]=1)

void LUdecomposition(double **A,double **L,double **U,int n){
    //loop through each column j
      for(int j=0;j<n;j++){
        //Compute U[i][j] for i<=j (if i>j U[i][j] is inialized as 0)
        // A[i][j]=Σ(k= 0 to i) (L[i][k] * U[k][j])
        for(int i=0;i<=j;i++){
            double sum=0;
            // sum= Σ(k=0 to i-1) (L[i][k] * U[k][j])
            // A[i][j]= sum + (L[i][i] * U[i][j])->{sum + ith term}
            // As L[i][i]=1;  U[i][j]=A[i][j]-sum;
            for(int k=0;k<i;k++){
                sum+=L[i][k]*U[k][j];
            }
            U[i][j]=A[i][j]-sum;
            //L[i][i]=1
            if(i==j){
                L[i][j]=1.0;
            }
        }

        //Compute L[i][j] for i>j (if i<j L[i][j] is inialized as 0 and for i=j it is 1)
        //A[i][j]=Σ(k= 0 to j) (L[i][k] * U[k][j])
        for(int i=j+1;i<n;i++){           
            // sum= Σ(k=0 to j-1) (L[i][k] * U[k][j])
            // A[i][j]= sum + (L[i][j] * U[j][j])->{sum + jth term}
            // L[i][j]=(A[i][j]-sum)/U[j][j];
            double sum=0;
            for(int k=0;k<j;k++){
                sum+=L[i][k]*U[k][j];
            }
            L[i][j]=(A[i][j]-sum)/U[j][j];
        }
      }
   }

 // Ax=b -> LUx=b -> (Assume Ux=y) then Ly=b

 // This function will compute y in Ly=b
void forwardSubstitution(double **L, double *b, double *y, int n){
     //Solve from top row → bottom row
    // b[i]= Σ(j=0 to i) (L[i][j] * y[j])  
    for(int i=0;i<n;i++){       
        // sum = Σ(j=0 to i-1) (L[i][j] * y[j])
        // b[i] = sum + (L[i][i] * y[i])->(sum + ith term)
        // As L[i][i]=1; b[i] = sum + y[i]
         double sum=0;
         for(int j=0;j<i;j++){
            sum+=L[i][j]*y[j];
         }
         y[i]=b[i]-sum;
    }
}

// This function will compute x in Ux=y
void backwardSubstitution(double **U, double *y, double *x, int n){
    // Solve from bottom row → top row
    // y[i]= Σ(j=i to n-1) (U[i][j] * x[j])  
    for(int i=n-1;i>=0;i--){
         // sum = Σ(j=i+1 to n-1) (U[i][j] * x[j]) 
         //  y[i] = (ith term ->)(U[i][i] * x[i]) + sum
         // x[i]=(y[i]-sum)/U[i][i]
        double sum=0;
        for(int j=i+1;j<n;j++){
            sum+=U[i][j]*x[j];
        }
        x[i]=(y[i]-sum)/U[i][i];
    }
}

int main(){
    // Opening input file(in read mode) and checking if it is a NULL pointer
    FILE *fin=fopen("input.txt", "r");
    if (!fin) {
        printf("Error: can't open input.txt\n");
        return 1;
    }
    int n;
    // Reading n(size of matrix) from input.txt
    fscanf(fin,"%d",&n);
    // Allocate memory dynamically to matrices A,L,U 
    // Here **A stores n pointers(where each pointer points to address of first element of each row)
    double **A=(double **)malloc(n*sizeof(double *));
    double **L=(double **)malloc(n*sizeof(double *));
    double **U=(double **)malloc(n*sizeof(double *));

    for(int i=0;i<n;i++){
         //Allocate memory dynamically to vectors A[i],L[i],U[i]
        // Here A[i] stores n double elements
        A[i] = (double *)malloc(n*sizeof(double));
        L[i] = (double *)malloc(n*sizeof(double));
        U[i] = (double *)malloc(n*sizeof(double));
    }
    //Allocate memory dynamically to vectors b,y,x
     double *b  = (double *)malloc(n*sizeof(double));
     double *y = (double *)malloc(n*sizeof(double));
     double *x  = (double *)malloc(n*sizeof(double));

     //Reading matrix A from fin(input file pointer)
     for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            fscanf(fin,"%lf",&A[i][j]);
        }
     }
     //Reading vector b from fin(input file pointer)
     for(int i=0;i<n;i++){
        fscanf(fin,"%lf",&b[i]);
     }
     //Closing the input file
     fclose(fin);
     //Intializing all L and U elements to 0
     for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){ 
            L[i][j]=0.0;
            U[i][j]=0.0;
      }
     }

     //Calling all needed functions 
     LUdecomposition(A,L,U,n);
     forwardSubstitution(L,b,y,n);
     backwardSubstitution(U,y,x,n);

     // Opening output file(in write mode) and checking if it is a NULL pointer
     FILE *fout = fopen("output.txt","w");
     if (!fout) {
        printf("Error:can't open output.txt\n");
        return 1;
     }

     // writing L matrix in output file
     fprintf(fout,"L matrix:\n");
     for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            fprintf(fout,"%.2f ",L[i][j]);
        }
        fprintf(fout,"\n");
     }

     //writing U matrix in output file
     fprintf(fout,"\n U matrix:\n");
     for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            fprintf(fout,"%.2f ",U[i][j]);
        }
        fprintf(fout,"\n");
     }

     //writing Solution vector in output file
     fprintf(fout, "\nSolution vector x:\n");
     for(int i=0;i<n;i++){
        fprintf(fout,"x[%d]=%.2f \n",i,x[i]);
     }

     //Closing the output file
     fclose(fout);
     //Freeing the dynamically allocated memory
     for(int i=0;i<n;i++){
     free(A[i]);
     free(L[i]);
     free(U[i]);
     }
     free(A); free(L); free(U);
     free(b); free(y); free(x);
     printf("Program finished.Check output.txt for results.\n");
     return 0;
     
}