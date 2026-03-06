#include <stdlib.h> 
#include <time.h>
#include "stdio.h"
#include <math.h>
#include "Simulator/sim.h"
#include "Simulator/norm.h"
#include <string.h>
#include <unistd.h>
#include <stdbool.h>
#include <stdint.h>

// d4 rotated rabi started 30/10/25
// -- includes all auxiliary qubits. 
// -- Errors to first TI rotation.
// -- Changed ZL measurement to be classical (measure all data qubits)
// -- Added detectors to final measurements -- should have agreement between stabiliser measurement result and measurements
// -- Z stab measurments are reversed CNOTs
// -- added functions to do each X stab and Z stab now, first tested in d2rotated_rabi_wfuncs.c


// This file runs a transversal injection Rabi experiment for 'reps' number of samples.
// It rotates n data qubits, measures all the stabilisers, measures ZL and reports if the state was |0>_L or |1>_L
// It prints each round of stabiliser results, then the detection events detected therein, then the final measurement of ZL to a file
// As described in the ReadMe file, after running the compiled version of this c file (or potentially running many in parallel and combining their files at the end) plot_data.py should be run


void apply_X_stabiliser(ds_Register reg, int aux, const int* indices, int n_indices,
                      int sweep, int stab_num, int num_stabs, int syndrome[][num_stabs], int* bit) {
    ///apply_X_stabiliser applies an X stabiliser to reg to the qubits specified by indices
    
    // Hadamard check qubit
    ds_Hadamard(reg, aux, 1);

    // Apply CNOTs between check qubit and data qubits
    for (int i = 0; i < n_indices; ++i)
        ds_cnot(reg, aux, indices[i], 1);

    // Hadamard check qubit
    ds_Hadamard(reg, aux, 1);

    // Record the measurement 
    syndrome[sweep][stab_num] = ds_measure(reg, 1, bit);

    // If measurement was 1 reset the auxiliary (with 0 in final argument -- means we're assuming any errors come from the measurement)
    if (syndrome[sweep][stab_num] == 1){ ds_X(reg, aux, 0);}
}


void apply_Z_stabiliser(ds_Register reg, int aux, const int* indices, int n_indices,
                      int sweep, int stab_num, int num_stabs, int syndrome[][num_stabs], int* bit){

    // CNOTs from data qubits to check qubits (equivalent to usual stabiliser check of CZ's from check to data sandwiched by Hadamards on check)
    for (int i = 0; i < n_indices; ++i) {
        ds_cnot(reg, indices[i], aux, 1); //ds_cnot(ds_Register reg, int qcont, int qtarg, int time);
    }

    // Record the measurement:
    syndrome[sweep][stab_num] = ds_measure(reg, 1, bit);

    if (syndrome[sweep][stab_num] == 1){ ds_X(reg, aux, 0);}

}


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

    if (distance != 4){
        printf("This module is for distance 4, please input distance 4");
        return 1;
    }

    printf("phi %f π, theta %f π, p %f, d %i rotated, sweeps %i,  \n", physphicoef,physthetacoef,p_error,distance,numsweeps);

    // Simulation of rot. d = 4

    int dataqubits, auxqubits, qubits, num_stabs;


    dataqubits = pow(distance, 2);
    auxqubits = dataqubits - 1; 
    qubits = dataqubits + auxqubits;
    num_stabs = dataqubits - 1;


    // Set up print to file:

    int pid;
    pid = getpid(); // to differentiate the files and combine them later

    char filename[100];

    sprintf(filename, "Results/data/d%drotated_%dq_p%.4f_theta%.3fπ_phi%.3fπ_sweeps%i_pid%i.dat", distance, qubits, p_error, physthetacoef, physphicoef, numsweeps, pid);
    
    FILE *output = fopen(filename, "a");



    if (!output) {
        perror("Couldn't open output file");
        exit(EXIT_FAILURE);
    }

    for(int ii = 0; ii < reps; ii++){

    printf("%i\n",ii);
    
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    uint64_t seed = ((uint64_t)ts.tv_nsec ^ (uint64_t)ts.tv_sec << 32) ^ (uint64_t)getpid(); // bitwise operations for more random seed
    
    printf("Initialising simulator:\n");
    ds_initialize_simulator(seed);

    printf("Creating register:\n");
    reg = ds_create_register(qubits, p_error, 0); 
    
    printf("Setting state:\n");
    ds_set_state(reg, 0, 1, 0); 

    printf("Doing rotations:\n");
    // Do transversal injection - i.e. rotate all the dataqubits. Note -ve angle as yrot and zrot go opposite direction to how theta and phi specified on Bloch sphere
        for(int j = 0; j < (dataqubits); j++){
            ds_yrot(reg, j, -phystheta, 1);
            if (physphi != 0){
                ds_zrot(reg, j, -physphi, 1);   
            }
        }
        // ds_print(reg);
        // printf("Above shows: \n state in binary : its coefficient : the number zero \n");


    //Parity checks. I.e. hadamard on auxiliary then controlled stabiliser on data qubits then hadamard on auxiliary (just turns into reverse CNOTS for Z stabs)

    int bit[1], syndrome[numsweeps][num_stabs], change[numsweeps-1][num_stabs];



    // Stabilisers:

    static const int X1[] = {0,1};
    static const int X2[] = {2,3};
    static const int X3[] = {1,2,5,6};
    static const int X4[] = {4,5,8,9};
    static const int X5[] = {6,7,10,11};
    static const int X6[] = {9,10,13,14};
    static const int X7[] = {12,13};
    static const int X8[] = {14,15};
    
    static const int Z1[] = {0,1,4,5};
    static const int Z2[] = {2,3,6,7};
    static const int Z3[] = {4,8};
    static const int Z4[] = {5,6,9,10};
    static const int Z5[] = {7,11};
    static const int Z6[] = {8,9,12,13};
    static const int Z7[] = {10,11,14,15};

    printf("Starting stabiliser checks:\n");
    
    // Loop over 'numsweeps' rounds of stabilizer measurements:
    for(int sweep = 0; sweep < numsweeps; sweep++) { 

        int aux = dataqubits; // first aux qubit
        int stab_num = 0;
        bit[0] = aux; // the first auxiliary qubit (referenced below just as 'bit' -- list of qubits to measure; will add 1 to it each time to use next auxiliary; its index is = #dataqubits as they are counted from 0).


        // X1
        printf("    X1\n");
        apply_X_stabiliser(reg, aux, X1, sizeof(X1)/sizeof(X1[0]), sweep, stab_num, num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;


        //X2
        printf("    X2\n");
        apply_X_stabiliser(reg, aux, X2, sizeof(X2)/sizeof(X2[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //X3
        printf("    X3\n");
        apply_X_stabiliser(reg, aux, X3, sizeof(X3)/sizeof(X3[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //X4
        printf("    X4\n");
        apply_X_stabiliser(reg, aux, X4, sizeof(X4)/sizeof(X4[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //X5
        printf("    X5\n");
        apply_X_stabiliser(reg, aux, X5, sizeof(X5)/sizeof(X5[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;
    
        //X6
        printf("    X6\n");
        apply_X_stabiliser(reg, aux, X6, sizeof(X6)/sizeof(X6[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //X7
        printf("    X7\n");
        apply_X_stabiliser(reg, aux, X7, sizeof(X7)/sizeof(X7[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //X8
        printf("    X8\n");
        apply_X_stabiliser(reg, aux, X8, sizeof(X8)/sizeof(X8[0]), sweep, stab_num, 
        num_stabs, syndrome, bit);
        
        aux++;
        bit[0] = aux;
        stab_num++;

        //Z1
        printf("    Z1\n");
        apply_Z_stabiliser(reg, aux, Z1, sizeof(Z1)/sizeof(Z1[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;

        //Z2
        printf("    Z2\n");
        apply_Z_stabiliser(reg, aux, Z2, sizeof(Z2)/sizeof(Z2[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;

        //Z3
        printf("    Z3\n");
        apply_Z_stabiliser(reg, aux, Z3, sizeof(Z3)/sizeof(Z3[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;

        //Z4
        printf("    Z4\n");
        apply_Z_stabiliser(reg, aux, Z4, sizeof(Z4)/sizeof(Z4[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;

        //Z5
        printf("    Z5\n");
        apply_Z_stabiliser(reg, aux, Z5, sizeof(Z5)/sizeof(Z5[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;


        //Z6
        printf("    Z6\n");
        apply_Z_stabiliser(reg, aux, Z6, sizeof(Z6)/sizeof(Z6[0]), sweep, stab_num, num_stabs, syndrome, bit);

        aux++;
        bit[0] = aux;
        stab_num++;


        //Z7
        printf("    Z7\n");
        apply_Z_stabiliser(reg, aux, Z7, sizeof(Z7)/sizeof(Z7[0]), sweep, stab_num, num_stabs, syndrome, bit);

    }

    // All the stabiliser results are now saved in the matrix 'syndrome'. Let's print them out:

    fprintf(output,"Stabiliser measurements:\n");
    printf("Stabiliser measurements:\n");

    for(int sweep = 0; sweep < numsweeps; sweep++){
        for(int j = 0; j < num_stabs; j++){
            fprintf(output,"%i",syndrome[sweep][j]);
            printf("%i",syndrome[sweep][j]);
        }
        fprintf(output,"\n");
        printf("\n");
    }
    
    // The detection event is 1 if corresponding syndrome change from round to round:
    fprintf(output,"Detection events: \n");
    printf("Detection events: \n");
    
    bool flag = false; // will flag if any detection event at all (for post-selection purposes)
    for(int i = 0; i < numsweeps - 1; i++){
        for(int j = 0; j < num_stabs; j++){
            change[i][j] = (syndrome[i][j] + syndrome[i+1][j]) %2;
            if (change[i][j] == 1){flag = true;}
            fprintf(output,"%i",change[i][j]);
            printf("%i",change[i][j]);
        }
        fprintf(output,"\n");
        printf("\n");
    }

    printf("Measuring data qubits:\n");
        int sum_of_measurement = 0; // used logical measurement
        int j;
        int ZLresult;

        // for (j=0; j<2*distance-1; j++){  // when running stab. measurements in parallel, each row would have 2d - 1 qubits (incl. data and auxiliary qubits):

        int measurements[dataqubits]; // initialise an array of size dataqubits

        for (j = 0; j < dataqubits; j++){  // measure all data qubits.
            
            bit[0]=j;
            int measurement = ds_measure(reg,1,bit); // recall: ds_measure(reg,nq2m,*lq2m)
            
            measurements[j] = measurement;
            
            if (j < distance){ // We'll take our Zl measurement to be the top row of data qubits (indices < d)
                sum_of_measurement = measurement + sum_of_measurement;
            }
        }
        
        // See if logical 0 or not 
        if(sum_of_measurement%2 == 1){ // if odd number of ones, then logical 1
            ZLresult = 1;
        }
        else{
            ZLresult = 0;
        }

    // NEW:
    // More detectors: See if the data qubit measurement results (in the Z basis) agree with the Z stabilisers.
    
    printf("Doing final detectors:\n");
    int classical_parity;
    int z_check = 4; // what number stabiliser the first z check is (counting from 0, i.e. zeroth stabiliser is X0)
    
    // Z1:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z1) / sizeof(Z1[0]); ++i) {
        const int k = Z1[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check

    // Z2:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z2) / sizeof(Z2[0]); ++i) {
        const int k = Z2[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check

    // Z3
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z3) / sizeof(Z3[0]); ++i) {
        const int k = Z3[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check

    //Z4:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z4) / sizeof(Z4[0]); ++i) {
        const int k = Z4[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check


    //Z5:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z5) / sizeof(Z5[0]); ++i) {
        const int k = Z5[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check


    //Z6:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z6) / sizeof(Z6[0]); ++i) {
        const int k = Z6[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    z_check = z_check + 1; // moving on to the next Z-check



    //Z7:
    classical_parity = 0;
    
    for (int i = 0; i != sizeof(Z7) / sizeof(Z7[0]); ++i) {
        const int k = Z7[i];
        classical_parity = (classical_parity + measurements[k]) % 2; // This gives us what the parity is of the measured data qubits 
    }

    if (classical_parity != syndrome[numsweeps - 1][z_check]){ // parity of the measured qubits should agree with measurement result of Z stabilisers.
        flag = true;
    }

    // z_check = z_check + 1; // moving on to the next Z-check


    // End of new detectors

    // post-select. Flag turned to true if any detection events
    if (flag == false){
        fprintf(output,"No detections\n");
        printf("No detections\n");
    }
    else {
        fprintf(output,"At least one detection\n");
        printf("At least one detection\n");}

    // Count logical 0 (yup if logical 0, nope if logical 1)
    if (ZLresult == 0){
        fprintf(output,"|0>_L \n\n"); 
        printf("|0>_L \n\n"); 
    }
    else fprintf(output,"|1>_L \n\n");
    printf("|1>_L \n\n");

    ds_destroy_register(reg);

    }  // end of for loop of all the samples
    
    fclose(output);
    
    return 0;

}

/*-----------------------end-------------------------------*/
