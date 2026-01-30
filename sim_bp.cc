#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <vector>
#include <cmath>
#include <bitset>
#include <string.h>
#include <iostream>
#include <iomanip> 
#include "sim_bp.h"

using namespace std;

class Predictor 
{
public:
    uint32_t predictions;
    uint32_t misses;
    uint32_t bhr_bits;
    uint32_t pc_bits;
    uint32_t index;
    uint32_t sets;
    uint32_t discard_bits;
    uint32_t bhr = 0;

    uint32_t *data;

    Predictor(uint32_t pc_bits, uint32_t bhr_bits){
        this->pc_bits = pc_bits;
        this->bhr_bits = bhr_bits;

        sets = 1 << pc_bits;
        discard_bits = 2;

        data = new uint32_t[sets];
        for (uint32_t i = 0; i < sets; i++) {
            data[i] =2;
        }
       
    }

    char read(uint32_t addr, char outcome, bool index_update = true, bool bhr_update = true) {
        uint32_t index;
        string binaryString = bitset<32>(addr).to_string();
        if(bhr_bits ==0){
            string index_substr = binaryString.substr(32 - discard_bits - pc_bits, pc_bits);
            index = stoul(index_substr, nullptr, 2);
        }
        else{
            string pc_substr = binaryString.substr(32 - discard_bits - pc_bits, pc_bits);
            string pcx_substr = pc_substr.substr(0, bhr_bits);
            string pcxx_substr = pc_substr.substr(bhr_bits, pc_bits - bhr_bits);
            uint32_t pcx = stoul(pcx_substr, nullptr,2);
            uint32_t xor_1 = pcx ^ bhr;
            string xor_substr = bitset<32>(xor_1).to_string().substr(32 - bhr_bits, bhr_bits);
            string index_substr = xor_substr + pcxx_substr;
            index = stoul(index_substr, nullptr, 2);
        }

        predictions++;

        char prediction = (data[index] >= 2) ? 't' : 'n';


        if(outcome == 't'){
            if (bhr_bits != 0 && bhr_update) {
                uint32_t r_shift = bhr >> 1;
                string shift_substr = bitset<32>(r_shift).to_string().substr(32 - bhr_bits + 1, bhr_bits - 1);
                shift_substr = '1' + shift_substr;
                bhr = stoul(shift_substr, nullptr, 2);
            }
            if (data[index] == 2 && index_update) {
                data[index]++;
            }
            else if (data[index] < 2 && index_update) {
                data[index]++;
                misses++;
            }
        }
        else if(outcome == 'n'){
            if (bhr_bits != 0 && bhr_update) {
            uint32_t r_shift = bhr >> 1;
            string shift_substr = bitset<32>(r_shift).to_string().substr(32 - bhr_bits, bhr_bits);
            bhr = stoul(shift_substr, nullptr, 2);
            }
            if(data[index] >= 2 && index_update) {
                data[index]--;
                misses++;
            }
            else if (data[index] == 1 && index_update){
                data[index]--;
            }
        }
        
        return prediction;
    
    }

};

class HybridPredictor 
{
public:
    uint32_t predictions;
    uint32_t misses;
    uint32_t bhr_bits;
    uint32_t pc_bits;
    uint32_t index;
    uint32_t sets;
    uint32_t discard_bits;
    uint32_t bhr = 0;

    Predictor* gshare;
    Predictor* bimodal;

    uint32_t *data;

    HybridPredictor(uint32_t pc_bits, uint32_t gshare_pc_bits, uint32_t gshare_bhr_bits, uint32_t bimodal_pc_bits){
        this->pc_bits = pc_bits;

        this->gshare = new Predictor(gshare_pc_bits,gshare_bhr_bits);
        this->bimodal = new Predictor(bimodal_pc_bits,0);

        sets = 1 << pc_bits;
        discard_bits = 2;

        data = new uint32_t[sets];
        for (uint32_t i = 0; i < sets; i++) {
            data[i] =1;
        }
    }

    uint32_t read(uint32_t addr, char outcome) {

        uint32_t index;
        string binaryString = bitset<32>(addr).to_string();
        string index_substr = binaryString.substr(32 - discard_bits - pc_bits, pc_bits);
        index = stoul(index_substr, nullptr, 2);

        char bimodal_result = bimodal->read(addr, outcome, false, false);
        char gshare_result = gshare->read(addr, outcome, false, false);

        predictions++;

        uint32_t predicted_value = data[index];

        char selected_pred = (predicted_value >= 2) ? gshare_result : bimodal_result;

        if (selected_pred != outcome) misses++;

        if (predicted_value >=2) {
            gshare->read(addr,outcome,true,false);
        } else {
            bimodal->read(addr,outcome,true,false);
        }

        bool g_correct = (gshare_result == outcome);
        bool b_correct = (bimodal_result == outcome);

        if (g_correct && !b_correct) {
            if (data[index] <3) data[index]++;
        } else if (!g_correct && b_correct) {
            if (data[index] >0) data[index]--;
        }

        if (gshare->bhr_bits !=0) {
            uint32_t r_shift = gshare->bhr >> 1;
            string shift_substr;
            if (outcome == 't') {
                shift_substr = bitset<32>(r_shift).to_string().substr(32 - gshare->bhr_bits +1, gshare->bhr_bits -1);
                shift_substr = '1' + shift_substr;
            } else {
                shift_substr = bitset<32>(r_shift).to_string().substr(32 - gshare->bhr_bits, gshare->bhr_bits);
            }
            gshare->bhr = stoul(shift_substr, nullptr, 2);
        }
    
        return 1;

    }


};

int main (int argc, char* argv[])
{
    FILE *FP;               
    char *trace_file;       
    bp_params params;       
    char outcome;           
    unsigned long int addr; 
    
    if (!(argc == 4 || argc == 5 || argc == 7))
    {
        printf("Error: Wrong number of inputs:%d\n", argc-1);
        exit(EXIT_FAILURE);
    }
    
    params.bp_name  = argv[1];
    Predictor *bimodal = nullptr;
    Predictor* gshare = nullptr;
    HybridPredictor *hybrid = nullptr;
    
    if(strcmp(params.bp_name, "bimodal") == 0)              
    {
        if(argc != 4)
        {
            printf("Error: %s wrong number of inputs:%d\n", params.bp_name, argc-1);
            exit(EXIT_FAILURE);
        }
        params.M2       = strtoul(argv[2], NULL, 10);
        trace_file      = argv[3];
        printf("COMMAND\n%s %s %lu %s\n", argv[0], params.bp_name, params.M2, trace_file);
        bimodal = new Predictor(params.M2,0);
    }
    else if(strcmp(params.bp_name, "gshare") == 0)          
    {
        if(argc != 5)
        {
            printf("Error: %s wrong number of inputs:%d\n", params.bp_name, argc-1);
            exit(EXIT_FAILURE);
        }
        params.M1       = strtoul(argv[2], NULL, 10);
        params.N        = strtoul(argv[3], NULL, 10);
        trace_file      = argv[4];
        printf("COMMAND\n%s %s %lu %lu %s\n", argv[0], params.bp_name, params.M1, params.N, trace_file);
        gshare = new Predictor(params.M1,params.N);

    }
    else if(strcmp(params.bp_name, "hybrid") == 0)          
    {
        if(argc != 7)
        {
            printf("Error: %s wrong number of inputs:%d\n", params.bp_name, argc-1);
            exit(EXIT_FAILURE);
        }
        params.K        = strtoul(argv[2], NULL, 10);
        params.M1       = strtoul(argv[3], NULL, 10);
        params.N        = strtoul(argv[4], NULL, 10);
        params.M2       = strtoul(argv[5], NULL, 10);
        trace_file      = argv[6];
        printf("COMMAND\n%s %s %lu %lu %lu %lu %s\n", argv[0], params.bp_name, params.K, params.M1, params.N, params.M2, trace_file);
        hybrid = new HybridPredictor(params.K,params.M1, params.N, params.M2);
    }
    else
    {
        printf("Error: Wrong branch predictor name:%s\n", params.bp_name);
        exit(EXIT_FAILURE);
    }
    
    
    FP = fopen(trace_file, "r");
    if(FP == NULL)
    {
        
        printf("Error: Unable to open file %s\n", trace_file);
        exit(EXIT_FAILURE);
    }
    
    char str[2];
    while(fscanf(FP, "%lx %s", &addr, str) != EOF)
    {
        
        outcome = str[0];
        if (hybrid != nullptr) {
            hybrid->read(addr,str[0]);
        }
        else if(bimodal != nullptr){
            bimodal->read(addr,str[0]);
        }
        else if(gshare != nullptr){
            gshare->read(addr,str[0]);
        }
    }
    if (hybrid != nullptr) {
        cout << "OUTPUT" << endl;
        cout << "number of predictions: " << hybrid->predictions << endl;
        cout << "number of mispredictions: " << hybrid->misses << endl;
        cout << fixed << setprecision(2) << "misprediction rate: " << (double)hybrid->misses / (double)hybrid->predictions * 100 << "%" << endl;
        cout << "FINAL CHOOSER CONTENTS" << endl;
        for (uint32_t i = 0; i < hybrid->sets; i++) {
            cout << i << " " << hybrid->data[i] << endl;
         }
        cout << "FINAL GSHARE CONTENTS" << endl;
        for (uint32_t i = 0; i < hybrid->gshare->sets; i++) {
            cout << i << " " << hybrid->gshare->data[i] << endl;
         }
        cout << "FINAL BIMODAL CONTENTS" << endl;
        for (uint32_t i = 0; i < hybrid->bimodal->sets; i++) {
            cout << i << " " << hybrid->bimodal->data[i] << endl;
         }
    }
    else if(bimodal != nullptr){
        cout << "OUTPUT" << endl;
        cout << "number of predictions: " << bimodal->predictions << endl;
        cout << "number of mispredictions: " << bimodal->misses << endl;
        cout << fixed << setprecision(2) << "misprediction rate: " << (double)bimodal->misses/(double)bimodal->predictions * 100 << "%" << endl;
        cout << "FINAL BIMODAL CONTENTS" << endl;
         for (uint32_t i = 0; i < bimodal->sets; i++) {
            cout << i << " " << bimodal->data[i] << endl;
        }
    }
    else if(gshare != nullptr){
        cout << "OUTPUT" << endl;
        cout << "number of predictions: " << gshare->predictions << endl;
        cout << "number of mispredictions: " << gshare->misses << endl;
        cout << fixed << setprecision(2) << "misprediction rate: " << (double)gshare->misses/(double)gshare->predictions * 100 << "%" << endl;
        cout << "FINAL GSHARE CONTENTS" << endl;
         for (uint32_t i = 0; i < gshare->sets; i++) {
            cout << i << " " << gshare->data[i] << endl;
        }
    }
    return 0;
}