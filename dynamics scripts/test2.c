/*double Temperaturas[5] = {1.361511, 1.474970, 1.588430, 1.701889, 1.815348};
int Tiempo_final[5] = {25000, 4000, 1000, 300, 130};


int main()
{

    FILE *fileG;
    FILE *fileN;

    Parametros p;
    Nfold nf;
    long long intentos,t;
    int N,n_sim,i,k,delta_M,M,ite,medida;
    char filename1[256], filename2[256];
    double intervalo,t_fin,corr,corr_antes,t_medida;

    p.L=8;
    p.J=1.0;
    p.H=-0.3;
    p.kBT=Temperaturas[0]*fabs(p.J); //T = 0.6Tc
    n_sim=10000;
    intervalo=0.1;
    t_fin=Tiempo_final[0];
    int NSIMS=50000;

    int red[p.L*p.L],red_inicial[p.L*p.L];

    N=p.L*p.L;
    nf.N=N;
    ini_ran(123456);
    int l;

    double SM[(int)t_fin],SE[(int)t_fin],SM2[(int)t_fin],SE2[(int)t_fin],SE4[(int)t_fin],SE3[(int)t_fin]; 
    double E;
    double Cv, ErrM, ErrE, ErrCv,mu4;
    long long t_anterior = 0, t_evento = 0;

    for(l=0;l<5;l++)
    {
        p.kBT=Temperaturas[l]*fabs(p.J); //T = 0.6Tc
        t_fin=Tiempo_final[l];

        snprintf(filename1, sizeof(filename1),"../data_results/Test2_Glauber_N=%d_J=%lf_H=%lf_kBT=%lf.csv",N,p.J,p.H,p.kBT);
        snprintf(filename2, sizeof(filename2),"../data_results/Test2_N-NF_N=%d_J=%lf_H=%lf_kBT=%lf.csv",N,p.J,p.H,p.kBT);

        fileG=fopen(filename1,"w");
        fileN=fopen(filename2,"w");

        if(fileG==NULL || fileN==NULL)
        {
        printf("Error al abrir el fichero");
        return 1;
        }

        fprintf(fileG,"# t MCSS M_med M_var E_med E_var Cv ErrM ErrE ErrCv\n");
        fprintf(fileN,"# t MCSS M_med M_var E_med E_var Cv ErrM ErrE ErrCv\n");

        

        //1. GENERAMOS LA CONFIGURACIÓN CON TODO ESPINES HACIA ARRIBA.

        //int i;
        for (i=0;i<N;i++)
        {
            red[i]=red_inicial[i]=1;
        }
        
        M=magnetizacion(p,red);
        E = energy(p,red);

        // INICIALIZAMOS TODAS EN 0

        for (i=0;i<(int)t_fin;i++)
        {
        SM[i] = 0;
        SE[i] = 0;
        SM2[i] = 0;
        SE2[i] = 0;
        SE3[i] = 0;
        SE4[i] = 0;
        }

        // TENEMOS QUE HACER 50000 SIMULACIONES PARA CADA TEMPERATURA, Y GUARDAR EL PROMEDIO DE <M(t)>, <E(t)> Y <H(t)> EN UN FICHERO. 
        for(n_sim = 0;n_sim<NSIMS;n_sim++)
        {
            //4. HACEMOS UN BUCLE PARA REALIZAR EL ESCAPE DEL SISTEMA HASTA QUE SE ALCANCE EL TIEMPO FINAL.
            t=0;
            while((double)t/N<t_fin) // t_fin = 10000 MCSS
            {
                intento_glauber(p,red);
               
                if(t%N == 0)
                {
                    M=magnetizacion(p,red);
                    E = energy(p,red);
                    SM[(int)t/N] += M;
                    SE[(int)t/N] += E;
                    SM2[(int)t/N] += M*M;
                    SE2[(int)t/N] += E*E;
                    SE3[(int)t/N] += E*E*E;
                    SE4[(int)t/N] += E*E*E*E;
                }
                    t+=1;
            }
            // HAY QUE HACER UN RESET EN LA RED (INICIALIZARLA SPIN UP)
            for (i=0;i<N;i++)
            {
                red[i]=1;
            }
        }

        for (i=0;i<(int)t_fin;i++)
        {
        
    
            SM[i] /= NSIMS;
            SE[i] /= NSIMS;
            SM2[i] = SM2[i]/NSIMS - SM[i]*SM[i];
            SE2[i] /= NSIMS;
            SE3[i] /= NSIMS;
            SE4[i] /= NSIMS;

            // Cuarto momento central de la energia
            mu4 = SE4[i] - 4.0*SE[i]*SE3[i] + 6.0*SE[i]*SE[i]*SE2[i] - 3.0*SE[i]*SE[i]*SE[i]*SE[i];

            // Varianzas
            SE2[i] -= SE[i]*SE[i];

            // Capacidad calorifica
            Cv = SE2[i]/(N*p.kBT*p.kBT);

            // Errores
            ErrM = sqrt(SM2[i]/NSIMS);
            ErrE = sqrt(SE2[i]/NSIMS);

            ErrCv = sqrt((mu4 - SE2[i]*SE2[i]) / NSIMS)/ (N * p.kBT * p.kBT);

            fprintf(fileG,"%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf\n",i,SM[i],SM2[i],SE[i],SE2[i],Cv,ErrM,ErrE,ErrCv);
        }
        // HEMOS TERMINADO CON GLAUBER, TENEMOS QUE RESETAR LA RED Y HACER EL N-FOLD WAY PARA LA MISMA TEMPERATURA.

        for (i=0;i<N;i++)
            {
                red[i]=1;
            }

        for (i=0;i<(int)t_fin;i++)
        {
        SM[i] = 0;
        SE[i] = 0;
        SM2[i] = 0;
        SE2[i] = 0;
        SE3[i] = 0;
        SE4[i] = 0;
        }

        // TENEMOS QUE HACER 50000 SIMULACIONES PARA CADA TEMPERATURA, Y GUARDAR EL PROMEDIO DE <M(t)>, <E(t)> Y <H(t)> EN UN FICHERO. 

        inicializar_nfold(p, &nf, red);
        

        for(n_sim = 0;n_sim<NSIMS;n_sim++)
        {
            t = 0;

            // Índice del próximo MCSS a muestrear
            k = 1;

            // Registrar t = 0 (estado inicial)
            M = magnetizacion(p, red);
            E = energy(p, red);

            SM[0]  += M;
            SE[0]  += E;
            SM2[0] += M*M;
            SE2[0] += E*E;
            SE3[0] += E*E*E;
            SE4[0] += E*E*E*E;

            while ((double)t/N < t_fin)
            {
                // Configuración ANTES del próximo evento
                M = magnetizacion(p, red);
                E = energy(p, red);

                t_anterior = t;

                paso_nfold(p, red, &nf, &intentos, &delta_M);

                t_evento = t_anterior + intentos;

                // Los instantes de muestreo anteriores al evento
                // corresponden a la configuración anterior.
                while (k < t_fin && (long long)k*N < t_evento)
                {
                    SM[k]  += M;
                    SE[k]  += E;
                    SM2[k] += M*M;
                    SE2[k] += E*E;
                    SE3[k] += E*E*E;
                    SE4[k] += E*E*E*E;

                    k++;
                }

                if (k < t_fin && (long long)k*N == t_evento)
                {
                    M = magnetizacion(p, red);
                    E = energy(p, red);

                    SM[k]  += M;
                    SE[k]  += E;
                    SM2[k] += M*M;
                    SE2[k] += E*E;
                    SE3[k] += E*E*E;
                    SE4[k] += E*E*E*E;

                    k++;
                }

                t = t_evento;
            }
            // HAY QUE HACER UN RESET EN LA RED (INICIALIZARLA SPIN UP)
            for (i=0;i<N;i++)
            {
                red[i]=1;
            }
            inicializar_nfold(p, &nf, red);
        }

        for (i=0;i<(int)t_fin;i++)
        {
       
            SM[i] /= NSIMS;
            SE[i] /= NSIMS;
            SM2[i] = SM2[i]/NSIMS - SM[i]*SM[i];
            SE2[i] /= NSIMS;
            SE3[i] /= NSIMS;
            SE4[i] /= NSIMS;

            // Cuarto momento central de la energia
            mu4 = SE4[i] - 4.0*SE[i]*SE3[i] + 6.0*SE[i]*SE[i]*SE2[i] - 3.0*SE[i]*SE[i]*SE[i]*SE[i];

            // Varianzas
            SE2[i] -= SE[i]*SE[i];

            // Capacidad calorifica
            Cv = SE2[i]/(N*p.kBT*p.kBT);

            // Errores
            ErrM = sqrt(SM2[i]/NSIMS);
            ErrE = sqrt(SE2[i]/NSIMS);

            ErrCv = sqrt((mu4 - SE2[i]*SE2[i]) / NSIMS)/ (N * p.kBT * p.kBT);

            fprintf(fileN,"%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf\n",i,SM[i],SM2[i],SE[i],SE2[i],Cv,ErrM,ErrE,ErrCv);
        }

        fclose(fileG);
        fclose(fileN);
    }
    
 }*/