#include "marco/Runtime/FMI3/FMI3.h"
#include <string.h>
#include <memory>

using namespace ::marco::fmi3;

bool FMI3(){
    return true;
}

//===---------------------------------------------------------------------===//
// FMUInstance
//===---------------------------------------------------------------------===//

namespace marco::fmi3{
    size_t FMUInstance::numFMUInstances{0};
    
    FMUInstance::FMUInstance(fmi3String name, fmi3String token, fmi3InstanceEnvironment env, fmi3LogMessageCallback logger) 
        : instantiationToken(token), instanceEnv(env), instanceLogger(logger) {
        if(numFMUInstances==0){
            if(!initialized){
                initialized = true;
                floats.resize(getTotalNumOfFloatVariable());
                ints.resize(getTotalNumOfIntegerVariable());
                bools.resize(getTotalNumOfBooleanVariable());
                for(fmi3ValueReference vr = 1; vr <= getNumOfVariables(); vr++ ){
                    if(isFloatVariable(vr)){
                        floats.push_back(vr);
                    }else if(isIntegerVariable(vr)){
                        ints.push_back(vr);
                    }else if(isBooleanVariable(vr)){
                        bools.push_back(vr);
                    }
                }
            }
            instanceName = name;
            createdName = false;
        }else{
            // create a new instance with suffix if it already exists at least 1
            std::string new_name = std::string(name) + "_" + std::to_string(numFMUInstances);
            instanceName = strdup(new_name.c_str());
            createdName = true;
        }
        numFMUInstances++;
    }

    FMUInstance::~FMUInstance(){
        // free the instanceName created by strdup
        if(createdName){
            free((void*)instanceName);
        }
        // delete the fmuState if exists
        if(fmuState){
            delete(fmuState);
        }
        numFMUInstances--;
    }
}

//===---------------------------------------------------------------------===//
// FMUState (not used for now)
//===---------------------------------------------------------------------===//

namespace marco::fmi3{
    void FMUState::init(size_t num_floats, size_t float_size, size_t num_ints, size_t int_size, size_t num_bools, size_t bool_size) {
        time = 0.0;
        if(num_floats > 0) {
            float_ptrs.resize(num_floats);
            float_sizes.resize(num_floats);
            float_values.resize(float_size);
            float_ptrs[0] = &float_values[0];
        }
        if(num_ints > 0) {
            int_ptrs.resize(num_ints);
            int_sizes.resize(num_ints);
            int_values.resize(int_size);
            int_ptrs[0] = &int_values[0];
        }
        if(num_bools > 0){
            bool_ptrs.resize(num_bools);
            bool_sizes.resize(num_bools);
            bool_values.resize(bool_size);
            bool_ptrs[0] = &bool_values[0].value;
        }
    }

    bool FMUState::getState() {
        time = getTime();
        size_t float_off = 0;
        int i = 0;
        for(fmi3ValueReference vr : FMUInstance::floats){
            size_t size = getVariableSize(vr);
            float_sizes.push_back(size);
            getFloatVariableValue(vr, float_ptrs[i], float_ptrs[i], 0, size, 1);
            float_off += size;
            float_ptrs.push_back(&float_values[float_off]);
            i++;
        }
        size_t int_off = 0;
        i = 0;
        for(fmi3ValueReference vr : FMUInstance::ints){
            size_t size = getVariableSize(vr);
            int_sizes.push_back(size);
            getIntegerVariableValue(vr, int_ptrs[i], int_ptrs[i], 0, size, 1);
            int_off += size;
            int_ptrs.push_back(&int_values[int_off]);
            i++;
        }
        size_t bool_off = 0;
        i = 0;
        for(fmi3ValueReference vr : FMUInstance::bools){
            size_t size = getVariableSize(vr);
            bool_sizes.push_back(size);
            getBooleanVariableValue(vr, bool_ptrs[i], bool_ptrs[i], 0, size, 1);
            bool_off += size;
            bool_ptrs.push_back(&bool_values[bool_off].value);
            i++;
        }
        return true;
    }
    
    bool FMUState::setState() {
        setTime(time);
        int i = 0;
        for(fmi3ValueReference vr : FMUInstance::floats){
            setFloatVariableValue(vr, float_ptrs[i], float_ptrs[i], 0, float_sizes[i], 1);
            i++;
        }
        i = 0;
        for(fmi3ValueReference vr : FMUInstance::ints){
            setIntegerVariableValue(vr, int_ptrs[i], int_ptrs[i], 0, int_sizes[i], 1);
            i++;
        }
        i = 0;
        for(fmi3ValueReference vr : FMUInstance::bools){
            getBooleanVariableValue(vr, bool_ptrs[i], bool_ptrs[i], 0, bool_sizes[i], 1);
            i++;
        }
        return true;
    }

}

//===---------------------------------------------------------------------===//
// FMI3Functions
//===---------------------------------------------------------------------===//
const char* fmi3GetVersion(){
    return fmi3Version;
}

fmi3Instance fmi3InstantiateCoSimulation(fmi3String                     instanceName,
    fmi3String                     instantiationToken,
    fmi3String                     resourcePath,
    fmi3Boolean                    visible,
    fmi3Boolean                    loggingOn,
    fmi3Boolean                    eventModeUsed,
    fmi3Boolean                    earlyReturnAllowed,
    const fmi3ValueReference       requiredIntermediateVariables[],
    size_t                         nRequiredIntermediateVariables,
    fmi3InstanceEnvironment        instanceEnvironment,
    fmi3LogMessageCallback         logMessage,
    fmi3IntermediateUpdateCallback intermediateUpdate){

    if(strcmp(instantiationToken, getInstantiationToken())){
        fmi3LogMessageCallback logger = loggingOn? logMessage : nullptr;
        // Only one instance
        if(FMUInstance::numFMUInstances == 0){
            FMUInstance* instance = new FMUInstance(getModelName(), instantiationToken, instanceEnvironment, logger);
            return (fmi3Instance) instance;
        }
    }
    return nullptr;
    
}

void fmi3FreeInstance(fmi3Instance instance){
    if(!instance) return;
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    // remove the instance created
    delete(fmuIns);
}

// FROM HERE only for single instance: Reset the global variables to their start value

fmi3Status fmi3Reset(fmi3Instance instance){
    if(instance){
        init();
        icModelBegin();
        solveICModel();
        icModelEnd();
    }
    return fmi3OK;     
}

fmi3Status fmi3GetFMUState(fmi3Instance instance, fmi3FMUState* FMUState){
    if(!instance){
        return fmi3Error;
    }
    if(!FMUState){
        return fmi3Error;
    }else{
        marco::fmi3::FMUState* state = new marco::fmi3::FMUState();
        state->init(getTotalNumOfFloatVariable(), getTotalSizeOfFloatVariable(),
            getTotalNumOfIntegerVariable(), getTotalSizeOfIntegerVariable(), getTotalNumOfBooleanVariable(), getTotalSizeOfBooleanVariable()
        );
        state->getState();
        *FMUState = (fmi3FMUState)state;
        return fmi3OK;
    }
}

fmi3Status fmi3SetFMUState (fmi3Instance instance, fmi3FMUState FMUState){
    if(!instance){
        return fmi3Error;
    }
    if(FMUState){
        marco::fmi3::FMUState* state = static_cast<marco::fmi3::FMUState*>(FMUState);
        state->setState();
    }
    return fmi3OK;
}

fmi3Status fmi3FreeFMUState(fmi3Instance instance, fmi3FMUState* FMUState){
    if(!instance) return fmi3Error;
    if(!FMUState || !*FMUState) return fmi3OK;
    marco::fmi3::FMUState* fmuState = static_cast<marco::fmi3::FMUState*>(*FMUState);
    // remove the fmuState
    delete(fmuState);
    *FMUState = nullptr;
    return fmi3OK;
}

//===---------------------------------------------------------------------===//
// FMI3Functions: Getter, Setter
//===---------------------------------------------------------------------===//

fmi3Status fmi3GetFloat64(fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Float64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(getFloatVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;  
}

fmi3Status fmi3GetInt64  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Int64 values[],
                                      size_t nValues){

    if(!instance) return fmi3Error;
    
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(getIntegerVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;  
}

fmi3Status fmi3GetBoolean (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Boolean values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(getBooleanVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;  
}

fmi3Status fmi3SetFloat64 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Float64 values[],
                                      size_t nValues){

    if(!instance) return fmi3Error;
    
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(setFloatVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;  
}

fmi3Status fmi3SetInt64  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Int64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(setIntegerVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;  
}

fmi3Status fmi3SetBoolean (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Boolean values[],
                                      size_t nValues){
    
    if(!instance) return fmi3Error;
    size_t offset = 0;
    for(size_t i = 0; nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(setBooleanVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    return fmi3OK;                                     
}
