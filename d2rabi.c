//include a bunch of stuff from the simulator (TheQ / the quokka) folder:

#include <stdlib.h> 
#include <time.h>
#include "stdio.h"
#include <math.h>
#include "Simulator/sim.h"
#include "Simulator/norm.h"
#include <string.h>
#include <unistd.h>
#include<stdbool.h>
#include <stdint.h>

// This file runs a transversal injection Rabi experiment for 'reps' number of samples.
// It rotates n data qubits, measures all the stabilisers, measures ZL and reports if the state was |0>_L or |1>_L
// It prints each round of stabiliser results, then the detection events detected therein, then the final measurement of ZL to a file
// As described in the ReadMe file, after running the compiled version of this c file (or potentially running many in parallel and combining their files at the end) FULLRABI_v5.2py should be run at the end to process and plot data


int main(int argc, char *argv[]){  
    double p_error, physphi, physphicoef, phystheta, physthetacoef;
    ds_Register reg; 
    int distance, numsweeps, reps; // reps is number of repetitions/samples to take 

    sscanf(argv[1],"%le",&physthetacoef); 
    sscanf(argv[2],"%le",&physphicoef);
    sscanf(argv[3],"%le",&p_error);
    sscanf(argv[4],"%i",&distance); 
    sscanf(argv[5],"%i",&numsweeps);
    sscanf(argv[6],"%i",&reps); 

    phystheta = physthetacoef * M_PI;
    physphi = physphicoef * M_PI;

    if (distance != 2){printf("This file is for distance 2\n");}

    printf("phi %f π, theta %f π, p %f, d %i, sweeps %i,  \n", physphicoef,physthetacoef,p_error,distance,numsweeps);

    // Simulation of unrot. d=3: 13 data qubits (numbered 0 to 12) and  1 auxiliary (numbered 13)
    // (Normally 12 auxiliarys but I'm just using one and resetting it)

    int dataqubits, auxqubits, qubits, num_stabs;

    dataqubits = pow(distance,2) + pow(distance - 1, 2); // unrotated surface code
    auxqubits = 1; // re-using one auxiliary 
    qubits = dataqubits + auxqubits;
    num_stabs = dataqubits-1;


    // Set up print to file:

    int pid;
    pid = getpid(); // to differentiate the files and combine them later

    char filename[100];

    sprintf(filename, "Results/data/d%d_p%.4f_theta%.3fπ_phi%.3fπ_sweeps%i_reps%i_pid%i.dat",distance, p_error, physthetacoef, physphicoef, numsweeps,reps, pid);
    FILE *output = fopen(filename, "a");

    if (!output) {
    perror("Erreur d’ouverture du fichier de sortie");
    exit(EXIT_FAILURE);
    }


    for(int ii = 0; ii < reps; ii++){

    printf("%i \n",ii);
    
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    uint64_t seed = ((uint64_t)ts.tv_nsec ^ (uint64_t)ts.tv_sec << 32) ^ (uint64_t)getpid(); // bitwise operations for more random seed
    ds_initialize_simulator(seed);

    
    reg = ds_create_register(qubits, p_error, 0); 
    ds_set_state(reg, 0, 1, 0); 

    // Do transversal injection - i.e. rotate all the dataqubits
        for(int j = 0; j < (dataqubits); j++){
            ds_yrot(reg, j, -phystheta, 0);
            ds_zrot(reg, j, -physphi, 0);   //-ve angle as yrot and zrot go opposite direction to how theta and phi specified on Bloch sphere
        }
        // ds_print(reg);
        // printf("Above shows: \n state in binary : its coefficient : the number zero \n");


    //Parity checks. I.e. hadamard on auxiliary then controlled (by auxiliary) stabiliser then hadamard on auxiliary (just turns into CNOTS for Z stabs)

    int X1, X2, Z1, Z2; //will store trajectory 
    int bit[1], syndrome[numsweeps][num_stabs], change[numsweeps-1][num_stabs];


    int aux = qubits - 1; //The last qubit is the auxiliary qubit which will be measured (minus 1 because we're starting from 0)
    bit[0] = aux; // This is necessary for all the lists of qubits to measure below ("bit)").

    // Loop over 'numsweeps' rounds of stabilizer measurements:
    for(int sweep = 0; sweep < numsweeps; sweep++) { 
        
        // Parity check K1

            ds_Hadamard(reg,aux,1);

            //Apply controlled XXXII

                static const int indicesK1[] = { 0,1,2 };

                for (int i = 0; i != sizeof(indicesK1) / sizeof(indicesK1[0]); ++i) {
                    const int k = indicesK1[i];
                    ds_cnot(reg,aux,k,1); //ds_cnot(ds_Register reg, int qcont, int qtarg, int time);
                }

            ds_Hadamard(reg,aux,1);
            
            syndrome[sweep][0] = ds_measure(reg,1,bit);  //probabilistic measurement (rather than forced w ds_set_measure)

            //Reset auxiliary if syndrome[sweep][0] stab was measured to one:
            if (syndrome[sweep][0] == 1){ ds_X(reg, aux, 1);}


        // Parity check K2 

            ds_Hadamard(reg,aux,1);

            //Apply controlled IIXXX

                static const int  indicesK2[] = { 2,3,4 };

                for (int i = 0; i != sizeof( indicesK2) / sizeof( indicesK2[0]); ++i) {
                    const int k =  indicesK2[i];
                    ds_cnot(reg,aux,k,1); //ds_cnot(ds_Register reg, int qcont, int qtarg, int time);
                }

            ds_Hadamard(reg,aux,1);

            syndrome[sweep][1] = ds_measure(reg,1,bit);

            //Reset auxiliary if syndrome[sweep][1] stab was measured to one:
            if (syndrome[sweep][1] == 1){ ds_X(reg, aux, 1);}


        // Parity check K3 = ZIZZI

            ds_Hadamard(reg,aux,1);

            //Apply controlled ZIZZI

                static const int indicesK3[] = { 0,2,3 };

                for (int i = 0; i != sizeof(indicesK3) / sizeof(indicesK3[0]); ++i) {
                    const int k = indicesK3[i];
                    
                    int control = aux;
                    int target = k;

                    //The CZ:
                    ds_Hadamard(reg, target, 1);
                    ds_cnot(reg, control, target, 1);
                    ds_Hadamard(reg, target, 1);
                }

            ds_Hadamard(reg,aux,1);

            // ds_set_measure(reg, 1, bit, Z1);

            syndrome[sweep][2] = ds_measure(reg,1,bit);

            // If measurement was 1 reset the auxiliary
            if (syndrome[sweep][2] == 1){ ds_X(reg, aux, 1);}
            


        
        // Parity check K4 = IZZIZ

            ds_Hadamard(reg,aux,1);

            //Apply controlled K4

                static const int indicesK4[] = { 1, 2, 4 };

                for (int i = 0; i != sizeof(indicesK4) / sizeof(indicesK4[0]); ++i) {
                    const int k = indicesK4[i];
                    
                    int control = aux;
                    int target = k;

                    //The CZ:
                    ds_Hadamard(reg, target, 1);
                    ds_cnot(reg, control, target, 1);
                    ds_Hadamard(reg, target, 1);
                }

            ds_Hadamard(reg,aux,1);

            syndrome[sweep][3] = ds_measure(reg,1,bit);


            if (syndrome[sweep][3] == 1){ ds_X(reg, aux, 1);}

    }

    // All the stabiliser results are now saved in the matrix 'syndrome'. Let's print them out:



    fprintf(output,"Stabiliser measurements:\n");

    for(int sweep = 0; sweep < numsweeps; sweep++){
        for(int j = 0; j < num_stabs; j++){
            fprintf(output,"%i",syndrome[sweep][j]);
        }
        fprintf(output,"\n");
    }
    
    // The detection event is 1 if corresponding syndrome change from round to round:
    fprintf(output,"Detection events: \n");
    
    bool flag = false; // will flag if any detection event at all (for post-selection purposes)
    for(int i = 0; i < numsweeps - 1; i++){
        for(int j = 0; j < num_stabs; j++){
            change[i][j] = (syndrome[i][j] + syndrome[i+1][j]) %2;
            if (change[i][j] == 1){flag = true;}
            fprintf(output,"%i",change[i][j]);
        }
        fprintf(output,"\n");
    }

    //Parity check ZLogical = ZZIII
    //Need to change this to be a classical parity check

    
       ds_Hadamard(reg,aux,1);

        //Apply controlled ZL

            for(int j = 0; j < 2; j++){

                int control = aux;
                int target = j;

                //The CZ:
                ds_Hadamard(reg, target, 1);
                ds_cnot(reg, control, target, 1);
                ds_Hadamard(reg, target, 1);
            }

        ds_Hadamard(reg,aux,1);

        int ZLresult;

        ZLresult = ds_measure(reg, 1, bit);

        // printf("ZL = ");
        // printf("%d\n",ZLresult);

    // post-select. Flag turned to true if any detection events
    if (flag == false){
        fprintf(output,"No detections\n");
    }
    else 
        fprintf(output,"At least one detection\n");

    // Count logical 0 (yup if logical 0, nope if logical 1)

    if (ZLresult == 0){
        fprintf(output,"|0>_L \n\n"); 
        }
        else fprintf(output,"|1>_L \n\n");

    ds_destroy_register(reg);

    }  // end of for loop of all the samples
    
    fclose(output);
    
    return 0;

}

;
/*-----------------------end-------------------------------*/