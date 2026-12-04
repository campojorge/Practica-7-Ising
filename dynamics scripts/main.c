#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "utils.h"
#include "Random_utils.h"
#include <time.h>


/*
int main(){

    FILE *f;

    Parametros p;

    int N,n_sim,i,k,M,ite,T,NUM_T;
    char filename1[256];
    double t_CPU;
    p.L=8;
    p.J=1.0;
    p.H=-0.3;
    N=(int)p.L*p.L;
    int red[p.L*p.L];
    n_sim=10000;
    NUM_T=18;
    double temp[] = {1.361511,1.474970,1.588430,1.701889,1.815348,1.928808,2.042267,2.155726,2.269185,3.403778,4.538371,5.672963,6.807556,10,20,30,40,50};


    for(T=0;T<NUM_T;T++){
        p.kBT=temp[T];
        ini_ran(123456);

        snprintf(filename1, sizeof(filename1),"../data_results/N=%d_J=%lf_H=%lf_kBT=%lf.csv",N ,p.J,p.H,p.kBT);
        f=fopen(filename1, "w");

        if (f == NULL) {
            printf("Error al abrir el fichero");
            return 1;
        }

        fprintf(f, "# simulacion iteraciones t_CPU MCSS\n");

        for(k=0;k<n_sim;k++){
            ite=0;
            clock_t inicio = clock();
            //Definimos la configuracion inicial: Todos los espines hacia arriba
            M=N;
            for(i=0;i<(p.L*p.L);i++){
                    red[i]=1;
            }
            
            while(M>0){
                intento_glauber(p,red);
                M=magnetizacion(p,red);
                ite++;
            }
            clock_t fin=clock();
            t_CPU = (double)(fin - inicio) / CLOCKS_PER_SEC;
            fprintf(f, "%d %d %.6f %.12g\n",k,ite,t_CPU,(double)ite/N);
        }
        fclose(f);
    }

    return 0;
}

*/


int main(){
    FILE *f;

    Parametros p;
    Nfold nf;
    long long intentos,t;
    int N,n_sim,i,k,delta_M,M,ite,NUM_T,T;
    char filename1[256];
    double t_CPU;
    

    p.L=8;
    p.J=1.0;
    p.H=-0.3;
    n_sim=10000;
    NUM_T=18;
    N=(int)p.L*p.L;
    nf.N = N;
    int red[p.L*p.L];
    double temp[] = {1.361511,1.474970,1.588430,1.701889,1.815348,1.928808,2.042267,2.155726,2.269185,3.403778,4.538371,5.672963,6.807556,10,20,30,40,50};

    for(T=0;T<NUM_T;T++){

        ini_ran(123456);
        p.kBT=temp[T];

        snprintf(filename1, sizeof(filename1),"../data_results/N-FW_N=%d_J=%lf_H=%lf_kBT=%lf.csv",N ,p.J,p.H,p.kBT);
        f=fopen(filename1, "w");

        if (f == NULL) {
            printf("Error al abrir el fichero");
            return 1;
        }

        fprintf(f, "# simulacion iteraciones t_CPU MCSS\n");

        for(k=0;k<n_sim;k++){
            ite=0;
            t=0;
            clock_t inicio = clock();
            //Definimos la configuracion inicial: Todos los espines hacia arriba
            M = N;
            for(i=0;i<(p.L*p.L);i++){
                    red[i]=1;
            }
            
            inicializar_nfold(p, &nf, red);

            while(M>0){
                paso_nfold(p,red,&nf,&intentos,&delta_M);
                M += delta_M;
                
                t+=intentos;
                ite++;
            }
            clock_t fin=clock();
            t_CPU = (double)(fin - inicio) / CLOCKS_PER_SEC;
            fprintf(f, "%d %d %.6f %.12g\n",k,ite,t_CPU,(double)t/N);
        }
        fclose(f);
    }
    return 0;
}




