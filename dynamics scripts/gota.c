#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "utils.h"
#include "Random_utils.h"
#include <time.h>


int guardar_configuracion(
    Parametros p,
    int red[],
    int M,
    long long t,
    long long ite,
    int porcentaje,
    const char *prefijo
){
    FILE *f;
    char filename[512];
    int i,j,N;

    N = p.L * p.L;

    snprintf(
        filename, sizeof(filename),
        "%s_m=%d.dat",
        prefijo, porcentaje
    );

    f = fopen(filename, "w");

    if(f == NULL){
        printf("Error al abrir %s\n", filename);
        return 0;
    }

    // Informacion de la configuracion

    fprintf(f, "# L = %d\n", (int)p.L);
    fprintf(f, "# J = %lf\n", p.J);
    fprintf(f, "# H = %lf\n", p.H);
    fprintf(f, "# kBT = %lf\n", p.kBT);
    fprintf(f, "# iteracion = %lld\n", ite);
    fprintf(f, "# MCSS = %.15g\n", (double)t/N);
    fprintf(f, "# M = %d\n", M);
    fprintf(f, "# m = %.12lf\n", (double)M/N);

    // Guardamos la matriz de espines

    for(i = 0; i < p.L; i++){
        for(j = 0; j < p.L; j++){
            fprintf(f, "%2d ", red[i*p.L + j]);

        }

        fprintf(f, "\n");
    }

    fclose(f);

    return 1;
}


int main(){

    FILE *f;

    Parametros p;
    Nfold nf;

    long long intentos, t, ite;

    int N, i, M, delta_M, save_each,guardar_evolucion,num_configuraciones,siguiente;

    char prefijo[256];
    char filename1[512];


    p.L = 8;
    p.J = 1.0;
    p.H = -0.05;
    p.kBT = 1.701889;
        

    int porcentajes[] = {100, 98, 95, 90, 75, 50, 25, 0}; // Valores de magnetizacion para guardar configuraciones expresados como porcentajes de la magnetizacion inicial
    save_each = 100;

    N = p.L * p.L;

    nf.N = N;

    int red[N];

    ini_ran(12);

    num_configuraciones =sizeof(porcentajes) / sizeof(porcentajes[0]);
    siguiente = 1;




    snprintf(prefijo, sizeof(prefijo),"../data_results/N-FW_L=%d_J=%lf_H=%lf_kBT=%lf",(int)p.L, p.J, p.H, p.kBT);

    snprintf(filename1, sizeof(filename1),"%s_evolution.csv",prefijo);

    f = fopen(filename1, "w");

    if(f == NULL){

        printf("Error al abrir el fichero\n");
        return 1;

    }

    fprintf(f, "# iteracion MCSS M m\n");


    ite = 0;
    t = 0;
    M = N;

    for(i = 0; i < N; i++){
        red[i] = 1;
    }

    inicializar_nfold(p, &nf, red);


    // Guardamos la magnetizacion inicial

    fprintf(f, "%lld %.15g %d %.12lf\n",ite, (double)t/N, M, (double)M/N);


    // Guardamos la configuracion inicial

    if(!guardar_configuracion(p, red, M, t, ite, 100, prefijo)){
        fclose(f);
        return 1;
    }



    while(M > 0){

        paso_nfold(p, red, &nf, &intentos, &delta_M);

        M += delta_M;
        t += intentos;
        ite++;

        guardar_evolucion = 0;



        while(siguiente < num_configuraciones && 100LL*M <= (long long)porcentajes[siguiente]*N){

            if(!guardar_configuracion(p,red,M,t,ite,porcentajes[siguiente],prefijo)){
                fclose(f);
                return 1;
            }

            printf("Configuracion guardada: ""m = %.4lf, MCSS = %.8g\n",(double)M/N,(double)t/N
            );
            siguiente++;
            guardar_evolucion = 1;

        }



        if(
            ite % save_each == 0 ||
            M <= 0 ||
            guardar_evolucion
        ){

            fprintf(
                f, "%lld %.15g %d %.12lf\n",
                ite,
                (double)t/N,
                M,
                (double)M/N
            );

        }

    }


    // ========================================================
    // 5. RESULTADOS FINALES
    // ========================================================

    printf("\n====================================\n");
    printf("SIMULACION FINALIZADA\n");
    printf("====================================\n");

    printf("L           = %d\n", (int)p.L);
    printf("N           = %d\n", N);
    printf("J           = %lf\n", p.J);
    printf("H           = %lf\n", p.H);
    printf("kBT         = %lf\n", p.kBT);
    printf("Iteraciones = %lld\n", ite);
    printf("MCSS        = %.15g\n", (double)t/N);
    printf("M final     = %d\n", M);

    fclose(f);

    return 0;
}