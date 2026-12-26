#include "marco/Runtime/FMI3/FMI3.h"
#include <string.h>
#include <memory>
#include <cstring>

using namespace ::marco::fmi3;

bool FMI3(){
    return true;
}

namespace marco::fmi3{

fmi3Status unsupported(fmi3Instance instance, fmi3String funcName) {
    if(instance){
        FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
        fmuIns->errorMsg(funcName, "Not supported.");
        fmuIns->terminate();
    }
    return fmi3Error;
}

void * allocateIntegerBuffer(size_t nValues){
    if(FMUInstance::getFMUInfo().integerBitWidth == 32) {
        size_t byteSize = nValues * sizeof(int32_t);
        return std::malloc(byteSize);
    }else if(FMUInstance::getFMUInfo().integerBitWidth == 64) {
        size_t byteSize = nValues * sizeof(int64_t);
        return std::malloc(byteSize);
    }
    return nullptr;
}


template <typename T>    
fmi3Status getFloatVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      T values[],
                                      size_t nValues, FMUInstance *fmuIns){
    if(fmuIns->state == StateMode::initializationMode)  {
        fmuIns->updateChanges();
    }
    size_t offset = 0;
    for(size_t i = 0; i < nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];

        if(offset > nValues || getVariableSize(vr) > nValues - offset){
            return fmi3Error;
        }

        if(fmuIns->state == StateMode::instantiated && !hasStart(vr) && !isInput(vr)){
            // cannot get start value
            return fmi3Error;
        }
        if(getFloatVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

template <typename T>
fmi3Status setFloatVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const T values[],
                                      size_t nValues, FMUInstance *fmuIns){
    size_t offset = 0;
    
    // Set condition
    if((fmuIns->state != StateMode::instantiated && fmuIns->state != StateMode::initializationMode)) {
        if(fmuIns->state == StateMode::stepMode){
            for(size_t i = 0; i < nValueReferences; i++){
                fmi3ValueReference vr = valueReferences[i];
                if(!isInput(vr)) return fmi3Error; 
            }
            fmuIns->isChanged = true;
        } else {
            return fmi3Error;
        }
    }
    
    for(size_t i = 0; i < nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        
        if(offset > nValues || getVariableSize(vr) > nValues - offset){
            return fmi3Error;
        }

        if(fmuIns->state == StateMode::instantiated || fmuIns->state == StateMode::initializationMode){
            if(hasStart(vr) || isInput(vr)){
                fmuIns->changeVariable(vr);
            }else{
                // cannot set start value
                return fmi3Error;
            }
        }
        if(setFloatVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

template <typename T>
fmi3Status getIntegerVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      T values[],
                                      size_t nValues, FMUInstance *fmuIns){
    if(fmuIns->state == StateMode::initializationMode)  {
        fmuIns->updateChanges();
    }
    size_t offset = 0;
    if(FMUInstance::getFMUInfo().integerBitWidth/8 != sizeof(values[0])){
        if(FMUInstance::getFMUInfo().integerBitWidth/8 > sizeof(values[0])) {
            void* valuesAddr = allocateIntegerBuffer(nValues);
            if(FMUInstance::getFMUInfo().integerBitWidth == 32) {
                int32_t* temp = static_cast<int32_t*>(valuesAddr);
                for(size_t i = 0; i < nValueReferences; i++){
                    fmi3ValueReference vr = valueReferences[i];
                    if(offset > nValues || getVariableSize(vr) > nValues - offset){
                        return fmi3Error;
                    }
                    if(fmuIns->state == StateMode::instantiated && !hasStart(vr) && !isInput(vr)){
                        // cannot get Start value
                        free(temp);
                        return fmi3Error;
                    }
                    if(getIntegerVariableValue(vr, &temp[offset], &temp[offset], 0, getVariableSize(vr), 1)){
                        offset += getVariableSize(vr);
                    }else{
                        free(temp);
                        return fmi3Error;
                    }
                }
                for(size_t i = 0; i < nValues; i++){
                    values[i] = static_cast<T>(temp[i]);
                }
            }else if(FMUInstance::getFMUInfo().integerBitWidth == 64){
                int64_t* temp = static_cast<int64_t*>(valuesAddr);
                for(size_t i = 0; i < nValueReferences; i++){
                    fmi3ValueReference vr = valueReferences[i];
                    if(offset > nValues || getVariableSize(vr) > nValues - offset){
                        return fmi3Error;
                    }
                    if(fmuIns->state == StateMode::instantiated && !hasStart(vr) && !isInput(vr)){
                        // cannot get Start value
                        free(temp);
                        return fmi3Error;
                    }
                    if(getIntegerVariableValue(vr, &temp[offset], &temp[offset], 0, getVariableSize(vr), 1)){
                        offset += getVariableSize(vr);
                    }else{
                        free(temp);
                        return fmi3Error;
                    }
                }
                for(size_t i = 0; i < nValues; i++){
                    values[i] = static_cast<T>(temp[i]);
                }
            }else{
                free(valuesAddr);
                return fmi3Error;
            }
            free(valuesAddr);
        }
    } else {
        for(size_t i = 0; i < nValueReferences; i++){
            fmi3ValueReference vr = valueReferences[i];
            if(offset > nValues || getVariableSize(vr) > nValues - offset){
                return fmi3Error;
            }
            if(fmuIns->state == StateMode::instantiated && !hasStart(vr) && !isInput(vr)){
                // cannot get Start value
                return fmi3Error;
            }
            if(getIntegerVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
                offset += getVariableSize(vr);
            }else{
                return fmi3Error;
            }
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

template <typename T>
fmi3Status setIntegerVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const T values[],
                                      size_t nValues, FMUInstance *fmuIns){
    size_t offset = 0;

    // Set condition
    if((fmuIns->state != StateMode::instantiated && fmuIns->state != StateMode::initializationMode)) {
        if(fmuIns->state == StateMode::stepMode){
            for(size_t i = 0; i < nValueReferences; i++){
                fmi3ValueReference vr = valueReferences[i];
                if(!isInput(vr)) return fmi3Error; 
            }
        } else {
            return fmi3Error;
        }
    }
    
    if(FMUInstance::getFMUInfo().integerBitWidth/8 != sizeof(values[0])){
        if(FMUInstance::getFMUInfo().integerBitWidth/8 > sizeof(values[0])) {
            void* valuesAddr = allocateIntegerBuffer(nValues);
            if(FMUInstance::getFMUInfo().integerBitWidth == 32) {
                int32_t* temp = static_cast<int32_t*>(valuesAddr);
                for(size_t i = 0; i < nValues; i++){
                    temp[i] = values[i];
                }
                for(size_t i = 0; i < nValueReferences; i++){
                    fmi3ValueReference vr = valueReferences[i];
                    if(offset > nValues || getVariableSize(vr) > nValues - offset){
                        return fmi3Error;
                    }

                    if(fmuIns->state == StateMode::instantiated || fmuIns->state == StateMode::initializationMode){
                        if(hasStart(vr) || isInput(vr)){
                            fmuIns->changeVariable(vr);
                        }else{
                            // cannot set start value
                            return fmi3Error;
                        }
                    }
                    if(setIntegerVariableValue(vr, &temp[offset], &temp[offset], 0, getVariableSize(vr), 1)){
                        offset += getVariableSize(vr);
                    }else{
                        free(temp);
                        return fmi3Error;
                    }
                    
                }
            }else if(FMUInstance::getFMUInfo().integerBitWidth == 64){
                int64_t* temp = static_cast<int64_t*>(valuesAddr);
                for(size_t i = 0; i < nValues; i++){
                    temp[i] = values[i];
                }
                for(size_t i = 0; i < nValueReferences; i++){
                    fmi3ValueReference vr = valueReferences[i];
                    if(offset > nValues || getVariableSize(vr) > nValues - offset){
                        return fmi3Error;
                    }

                    if(fmuIns->state == StateMode::instantiated || fmuIns->state == StateMode::initializationMode){
                        if(hasStart(vr) || isInput(vr)){
                            fmuIns->changeVariable(vr);
                        }else{
                            free(temp);
                            // cannot set start value
                            return fmi3Error;
                        }
                    }
                    if(setIntegerVariableValue(vr, &temp[offset], &temp[offset], 0, getVariableSize(vr), 1)){
                        offset += getVariableSize(vr);
                    }else{
                        free(temp);
                        return fmi3Error;
                    }
                }
            }else{
                free(valuesAddr);
                return fmi3Error;
            }
            free(valuesAddr);
        }
    } else {
        for(size_t i = 0; i < nValueReferences; i++){
            fmi3ValueReference vr = valueReferences[i];
            if(offset > nValues || getVariableSize(vr) > nValues - offset){
                return fmi3Error;
            }

            if(fmuIns->state == StateMode::instantiated || fmuIns->state == StateMode::initializationMode){
                if(hasStart(vr) || isInput(vr)){
                    fmuIns->changeVariable(vr);
                }else{
                    // cannot set start value
                    return fmi3Error;
                }
            }
            if(setIntegerVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
                offset += getVariableSize(vr);
            }else{
                return fmi3Error;
            }
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

fmi3Status getBooleanVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      bool values[],
                                      size_t nValues, FMUInstance *fmuIns){
    if(fmuIns->state == StateMode::initializationMode)  {
        fmuIns->updateChanges();
    }
    size_t offset = 0;
    for(size_t i = 0; i < nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];
        if(offset > nValues || getVariableSize(vr) > nValues - offset){
            return fmi3Error;
        }
        if(fmuIns->state == StateMode::instantiated && !hasStart(vr) && !isInput(vr)){
            // cannot get start value
            return fmi3Error;
        }
        if(getBooleanVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

fmi3Status setBooleanVariable(const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const bool values[],
                                      size_t nValues, FMUInstance *fmuIns){
    size_t offset = 0;
    
    // Set condition
    if((fmuIns->state != StateMode::instantiated && fmuIns->state != StateMode::initializationMode)) {
        if(fmuIns->state == StateMode::stepMode){
            for(size_t i = 0; i < nValueReferences; i++){
                fmi3ValueReference vr = valueReferences[i];
                if(!isInput(vr)) return fmi3Error; 
            }
        } else {
            return fmi3Error;
        }
    }

    for(size_t i = 0; i < nValueReferences; i++){
        fmi3ValueReference vr = valueReferences[i];

        if(offset > nValues || getVariableSize(vr) > nValues - offset){
            return fmi3Error;
        }

        if(fmuIns->state == StateMode::instantiated || fmuIns->state == StateMode::initializationMode){
            if(hasStart(vr) || isInput(vr)){
                fmuIns->changeVariable(vr);
            }else{
                // cannot set start value
                return fmi3Error;
            }
        }
        if(setBooleanVariableValue(vr, &values[offset], &values[offset], 0, getVariableSize(vr), 1)){
            offset += getVariableSize(vr);
        }else{
            return fmi3Error;
        }
    }
    if(offset == nValues){
        return fmi3OK;
    }else {
        return fmi3Error;
    }
}

}


//===---------------------------------------------------------------------===//
// FMUInstance
//===---------------------------------------------------------------------===//

namespace marco::fmi3{
    FMUInfo &FMUInstance::getFMUInfo() {
        static FMUInfo info;
        return info;
    }
    
    FMUInstance::FMUInstance(fmi3String name, fmi3String token, fmi3InstanceEnvironment env, fmi3LogMessageCallback logger, fmi3Boolean log) 
        : instantiationToken(token), instanceEnv(env), instanceLogger(logger), logOn(log) {
        if(getFMUInfo().numFMUInstances==0){
            if(!getFMUInfo().initialized){
                getFMUInfo().initialized = true;
                getFMUInfo().realBitWidth = getRealBitWidth();
                getFMUInfo().integerBitWidth = getIntegerBitWidth();
                getFMUInfo().totalNumOfVariables = getNumOfVariables()+1;
                getFMUInfo().floats.reserve(getTotalNumOfFloatVariable());
                getFMUInfo().ints.reserve(getTotalNumOfIntegerVariable());
                getFMUInfo().bools.reserve(getTotalNumOfBooleanVariable());
                size_t floatIndex = 0, intIndex = 0, boolIndex = 0;
                for(fmi3ValueReference vr = 1; vr <= getNumOfVariables(); vr++ ){
                    if(isFloatVariable(vr)){
                        getFMUInfo().floats.push_back(vr);
                        getFMUInfo().indices[vr] = floatIndex++;
                    }else if(isIntegerVariable(vr)){
                        getFMUInfo().ints.push_back(vr);
                        getFMUInfo().indices[vr] = intIndex++;
                    }else if(isBooleanVariable(vr)){
                        getFMUInfo().bools.push_back(vr);
                        getFMUInfo().indices[vr] = boolIndex++;
                    }
                }
            }
            instanceName = name;
            createdName = false;
        }else{
            // create a new instance with suffix if it already exists at least 1
            std::string new_name = std::string(name) + "_" + std::to_string(getFMUInfo().numFMUInstances);
            instanceName = strdup(new_name.c_str());
            createdName = true;
        }
        // set changed size
        changed = std::make_unique<bool[]>(getFMUInfo().totalNumOfVariables);
        // initialize changed to false
        std::memset(changed.get(), 0, getFMUInfo().totalNumOfVariables);
        // create solver
        solver = new Solver();
        getFMUInfo().numFMUInstances++;
    }

    FMUInstance::~FMUInstance(){
        // free the instanceName created by strdup
        if(createdName){
            logMsg(fmi3Warning, "", "Free createdName");
            free(const_cast<char*>(instanceName));
        }
        // delete the fmuState if exists
        if(fmuState){
            logMsg(fmi3Warning, "", "Free fmuState");
            delete(fmuState);
        }
        if(solver){
            logMsg(fmi3Warning, "", "Free solver");
            delete(solver);
        }
        getFMUInfo().numFMUInstances--;
    }

    void FMUInstance::updateChanges(){
        if(isChanged && !icEnd) {
            updateVariables(changed.get(), changed.get(), 0, getFMUInfo().totalNumOfVariables, 1);
            // reset changed
            std::memset(changed.get(), 0, getFMUInfo().totalNumOfVariables);
        }
        isChanged = false;
    }

    void FMUInstance::changeVariable(fmi3ValueReference vr) {
        isChanged = true;
        changed[vr] = true;
    }

    void FMUInstance::logMsg(fmi3Status status, fmi3String category, fmi3String msg){
        if(!instanceLogger || !instanceEnv){
            return;
        }
        std::string new_msg = "(" + std::string(instanceName) + ")" + std::string(msg);
        instanceLogger(instanceEnv, status, category, new_msg.c_str());
    }

    // Error Msg
    void FMUInstance::errorMsg(fmi3String functionName, fmi3String msg){
        std::string err_msg = std::string(functionName) + ": " + std::string(msg);
        logMsg(fmi3Error, "", err_msg.c_str());
        terminate();
    }

    // Function Failure
    void FMUInstance::functionErrMsg(fmi3String msg){
        std::string err_msg = std::string(msg) + " failed";
        logMsg(fmi3Error, "", err_msg.c_str());
        terminate();
    }

    // Terminate
    void FMUInstance::terminate(){
        state = StateMode::terminated;
        if(!icEnd){
            icModelEnd();
            icEnd = true;
        }
        if(!dynEnd){
            dynamicModelEnd();
            dynEnd = true;
            solver->simulationInfo.stepDefined = false;
        }
        logMsg(fmi3OK, "", "Instance terminated");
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
        changed = std::make_unique<bool[]>((getNumOfVariables()+1));
    }

    bool FMUState::getState(FMUInstance* instance) {
        time = getTime();
        std::copy_n(instance->changed.get(), FMUInstance::getFMUInfo().totalNumOfVariables, changed.get());
        state = instance->state;
        isChanged = instance->isChanged;
        icEnd = instance->icEnd;
        dynEnd = instance->dynEnd;
        simulationInfo = instance->solver->simulationInfo;
        loadState(FMUInstance::getFMUInfo().floats, FMUInstance::getFMUInfo().ints, FMUInstance::getFMUInfo().bools);
        return true;
    }
    
    bool FMUState::setState(FMUInstance* instance) {
        if (icEnd && !instance->icEnd){
            icModelEnd();
        }else if (!instance->dynEnd){
            dynamicModelEnd();
        }
        if(!icEnd && instance->icEnd) {
            icModelBegin();
        }
        setTime(time);
        std::copy_n(changed.get(), FMUInstance::getFMUInfo().totalNumOfVariables, instance->changed.get());
        instance->state = state;
        instance->isChanged = isChanged;
        instance->icEnd = icEnd;
        instance->dynEnd = dynEnd;
        instance->solver->simulationInfo = simulationInfo;
        saveState(FMUInstance::getFMUInfo().floats, FMUInstance::getFMUInfo().ints, FMUInstance::getFMUInfo().bools);
        
        if(!dynEnd) { // setup for IDA solver
            instance->solver->initialize(getTime(), simulationInfo.stopTimeDefined, simulationInfo.stopTime, simulationInfo.tolDefined, simulationInfo.tolerance);
            instance->solver->updateStepSize(simulationInfo.firstStepSize);
            dynamicModelBegin();
            instance->solver->start(simulationInfo.firstStepSize);
        }
        return true;
    }

    bool FMUState::loadState(const std::vector<fmi3ValueReference> &floats, const std::vector<fmi3ValueReference> &ints, const std::vector<fmi3ValueReference> &bools) {
    
        size_t float_off = 0;
        int i = 0;
        for(fmi3ValueReference vr : floats){
            size_t size = getVariableSize(vr);
            float_sizes[i] = size;
            float_ptrs[i] = &float_values[float_off];
            getFloatVariableValue(vr, float_ptrs[i], float_ptrs[i], 0, size, 1);
            float_off += size;
            i++;
        }
        size_t int_off = 0;
        i = 0;
        for(fmi3ValueReference vr : ints){
            size_t size = getVariableSize(vr);
            int_sizes[i] = size;
            int_ptrs[i] = &int_values[int_off];
            getIntegerVariableValue(vr, int_ptrs[i], int_ptrs[i], 0, size, 1);
            int_off += size;
            i++;
        }
        size_t bool_off = 0;
        i = 0;
        for(fmi3ValueReference vr : bools){
            size_t size = getVariableSize(vr);
            bool_sizes[i] = size;
            bool_ptrs[i] = &bool_values[bool_off].value;
            getBooleanVariableValue(vr, bool_ptrs[i], bool_ptrs[i], 0, size, 1);
            bool_off += size;
            i++;
        }
        return true;
    }

    bool FMUState::saveState(const std::vector<fmi3ValueReference> &floats, const std::vector<fmi3ValueReference> &ints, const std::vector<fmi3ValueReference> &bools) {
        
        int i = 0;
        for(fmi3ValueReference vr : floats){
            setFloatVariableValue(vr, float_ptrs[i], float_ptrs[i], 0, float_sizes[i], 1);
            i++;
        }
        i = 0;
        for(fmi3ValueReference vr : ints){
            setIntegerVariableValue(vr, int_ptrs[i], int_ptrs[i], 0, int_sizes[i], 1);
            i++;
        }
        i = 0;
        for(fmi3ValueReference vr : bools){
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

    if(!strcmp(instantiationToken, getInstantiationToken())){
        logMessage(instanceEnvironment, fmi3OK, "", "InstanceTokens match");
        // Only one instance
        if(FMUInstance::getFMUInfo().numFMUInstances == 0){
            FMUInstance* instance = new FMUInstance(getModelName(), instantiationToken, instanceEnvironment, logMessage, loggingOn);
            // instantiate FMU
            init();
            icModelBegin();
            // icModel need end
            instance->icEnd = false;
            solveICModel();
            //icModelEnd();
            instance->state = StateMode::instantiated;
            logMessage(instanceEnvironment, fmi3OK, "", "FMU instantiated");
            return (fmi3Instance) instance;
        } else {
            logMessage(instanceEnvironment, fmi3Error, "", "Only one fmi3Instance per process.");
            return nullptr;
        }
    }
    logMessage(instanceEnvironment, fmi3Error, "", "InstanceTokens did not match");
    return nullptr;
    
}

void fmi3FreeInstance(fmi3Instance instance){
    if(!instance) return;
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    // remove the instance created
    delete(fmuIns);
}

// FMU without LogCategories
fmi3Status fmi3SetDebugLogging (fmi3Instance instance,
                                           fmi3Boolean loggingOn,
                                           size_t nCategories,
                                           const fmi3String categories[]){
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    fmuIns->logOn = loggingOn;
    return fmi3OK;
}

// FROM HERE only for single instance: Reset the global variables to their start value

fmi3Status fmi3Reset(fmi3Instance instance){
    if(instance){
        static_cast<FMUInstance *>(instance)->terminate();
        init();
        setTime(0);
        icModelBegin();
        static_cast<FMUInstance *>(instance)->icEnd = false;
        static_cast<FMUInstance *>(instance)->dynEnd = true;
        solveICModel();
        std::memset(((FMUInstance*)instance)->changed.get(), 0, FMUInstance::getFMUInfo().totalNumOfVariables);
        ((FMUInstance*)instance)->state = StateMode::instantiated;
        static_cast<FMUInstance *>(instance)->logMsg(fmi3OK, "", "Instance reset");
    }
    return fmi3OK;     
}

fmi3Status fmi3GetFMUState(fmi3Instance instance, fmi3FMUState* FMUState){
    if(!instance){
        return fmi3Error;
    }
    FMUInstance* ins = static_cast<FMUInstance *>(instance);
    if(!FMUState){
        ins->errorMsg(__func__, "Invalid FMU State.");
        return fmi3Error;
    }else{
        marco::fmi3::FMUState* state = new marco::fmi3::FMUState();
        state->init(getTotalNumOfFloatVariable(), getTotalSizeOfFloatVariable(),
            getTotalNumOfIntegerVariable(), getTotalSizeOfIntegerVariable(), getTotalNumOfBooleanVariable(), getTotalSizeOfBooleanVariable()
        );

        state->getState(ins);
        *FMUState = (fmi3FMUState)state;
        return fmi3OK;
    }
}

fmi3Status fmi3SetFMUState (fmi3Instance instance, fmi3FMUState FMUState){
    if(!instance){
        return fmi3Error;
    }
    if(FMUState){
        marco::fmi3::FMUInstance* ins = static_cast<marco::fmi3::FMUInstance*>(instance);
        marco::fmi3::FMUState* state = static_cast<marco::fmi3::FMUState*>(FMUState);
        state->setState(ins);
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

// TODO: Need to check the bitwidth of the variable type

fmi3Status fmi3GetFloat32(fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Float32 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(FMUInstance::getFMUInfo().realBitWidth == 32 && getFloatVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }
}

fmi3Status fmi3GetFloat64(fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Float64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(FMUInstance::getFMUInfo().realBitWidth == 64 && getFloatVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    } 
}

fmi3Status fmi3GetInt8 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Int8 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                 
}

fmi3Status fmi3GetUInt8 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3UInt8 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                      
}

fmi3Status fmi3GetInt16 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Int16 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                
}

fmi3Status fmi3GetUInt16 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3UInt16 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                      
}

fmi3Status fmi3GetInt32  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Int32 values[],
                                      size_t nValues){

    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }  
}

fmi3Status fmi3GetUInt32 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3UInt32 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                        
}

fmi3Status fmi3GetInt64  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Int64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }   
}

fmi3Status fmi3GetUInt64 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3UInt64 values[],
                                      size_t nValues){

    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getIntegerVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                       
}

fmi3Status fmi3GetBoolean (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Boolean values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(getBooleanVariable(valueReferences, nValueReferences, values, nValues, fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }  
}

fmi3Status fmi3SetFloat32 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Float32 values[],
                                      size_t nValues){

    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(FMUInstance::getFMUInfo().realBitWidth == 32 && setFloatVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }   
}

fmi3Status fmi3SetFloat64 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Float64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(FMUInstance::getFMUInfo().realBitWidth == 64 && setFloatVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                     
}

fmi3Status fmi3SetInt8 (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Int8 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }  
}

fmi3Status fmi3SetUInt8  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3UInt8 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }    
}

fmi3Status fmi3SetInt16  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Int16 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }   
}

fmi3Status fmi3SetUInt16  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3UInt16 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }  
}

fmi3Status fmi3SetInt32  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Int32 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }  
}

fmi3Status fmi3SetUInt32  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3UInt32 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }    
}

fmi3Status fmi3SetInt64  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Int64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }    
}

fmi3Status fmi3SetUInt64  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3UInt64 values[],
                                      size_t nValues){
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setIntegerVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }     
}

fmi3Status fmi3SetBoolean (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Boolean values[],
                                      size_t nValues){
    
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance *>(instance);
    if(setBooleanVariable(valueReferences, nValueReferences, values, nValues, 
        fmuIns) == fmi3OK){
        return fmi3OK;
    }else{
        fmuIns->functionErrMsg(__func__);
        return fmi3Error;
    }                                     
}


//===---------------------------------------------------------------------===//
// FMI3Functions: Initialization Mode
//===---------------------------------------------------------------------===//
fmi3Status fmi3EnterInitializationMode (fmi3Instance instance,
                                                   fmi3Boolean toleranceDefined,
                                                   fmi3Float64 tolerance,
                                                   fmi3Float64 startTime,
                                                   fmi3Boolean stopTimeDefined,
                                                   fmi3Float64 stopTime) {

    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state != StateMode::instantiated) {
        fmuIns->errorMsg(__func__, "Not in Instanstiated State.");
        return fmi3Error;
    }

    fmuIns->solver->simulationInfo.startTime = startTime;
    setTime(startTime);
    if(startTime != 0) {
        fmuIns->changeVariable(0);
    }
    if(stopTimeDefined){
        // StopTime cannot be before StartTime
        if(stopTime<startTime){
            fmuIns->terminate();
            return fmi3Error;
        }
    }
    
    fmuIns->updateChanges();

    fmuIns->solver->initialize(startTime, stopTimeDefined, stopTime, toleranceDefined, tolerance);
    fmuIns->state = StateMode::initializationMode;
    return fmi3OK;
}

fmi3Status fmi3ExitInitializationMode (fmi3Instance instance) {
    if(!instance) return fmi3Error;
    
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state == StateMode::initializationMode) {
        fmuIns->updateChanges();
        icModelEnd();
        fmuIns->icEnd = true;
        
        fmuIns->state = StateMode::stepMode;
        std::string msg = "In Step Mode, current time = " + std::to_string(getTime());
        fmuIns->logMsg(fmi3OK, "", msg.c_str());
        return fmi3OK;
    }else{
        fmuIns->errorMsg(__func__, "Instance not in initialization mode");
        return fmi3Error;
    }
    
}

fmi3Status fmi3Terminate (fmi3Instance instance) {
    if(!instance) return fmi3Error;
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state == StateMode::stepMode) {
        fmuIns->terminate();
        return fmi3OK;
    }
    fmuIns->errorMsg(__func__, "No simulation to be terminated");
    return fmi3Error;
    
}

//===---------------------------------------------------------------------===//
// FMI3Functions: Step Mode
//===---------------------------------------------------------------------===//
fmi3Status fmi3EnterStepMode (fmi3Instance instance) {
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    fmuIns->state = StateMode::stepMode;
    return fmi3OK;
}

fmi3Status fmi3DoStep (fmi3Instance instance,
                                  fmi3Float64 currentCommunicationPoint,
                                  fmi3Float64 communicationStepSize,
                                  fmi3Boolean noSetFMUStatePriorToCurrentPoint,
                                  fmi3Boolean* eventHandlingNeeded,
                                  fmi3Boolean* terminateSimulation,
                                  fmi3Boolean* earlyReturn,
                                  fmi3Float64* lastSuccessfulTime){
    if(!instance) return fmi3Error;
    // double time = getTime();
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state != StateMode::stepMode){
        fmuIns->errorMsg(__func__, "Instance not in Step Mode: cannot run fmi3DoStep function");
        return fmi3Error;
    }                                 
    
    if(communicationStepSize<=0){
        fmuIns->errorMsg(__func__, "Negative communicationStepSize not allowed");
        return fmi3Error;
    }
    
    if(fmuIns->solver->simulationInfo.stopTimeDefined && currentCommunicationPoint+communicationStepSize > fmuIns->solver->simulationInfo.stopTime) {
        fmuIns->errorMsg(__func__, "The requested communication step would exceed the defined stop time.");
        return fmi3Error;
    }
    
    fmuIns->solver->updateStepSize(communicationStepSize);
    if(fmuIns->dynEnd){
        if(currentCommunicationPoint == fmuIns->solver->simulationInfo.startTime){
            dynamicModelBegin();
            fmuIns->dynEnd = false;
            fmuIns->solver->start(communicationStepSize);
        }else {
            fmuIns->errorMsg(__func__, "Mismatch between start time and current communication point.");
            return fmi3Error;
        }
    }

    if(fmuIns->isChanged){
        fmuIns->solver->updateVariables();
        fmuIns->updateChanges();
    }

    if(!(fmuIns->solver->doStep(currentCommunicationPoint, communicationStepSize))) {
        fmuIns->errorMsg(__func__, "Error in solver doStep, maybe wrong step size.");
        return fmi3Error;
    }
    // dynamicModelEnd();
    // Simulation terminated
    std::string msg = "Step Done, current time = " + std::to_string(getTime());
    fmuIns->logMsg(fmi3OK, "", msg.c_str());
    return fmi3OK;                              
}

//===---------------------------------------------------------------------===//
// FMI3Functions: Configuration Mode
//===---------------------------------------------------------------------===//

// TODO: For Structural Parameters (Not Supported)
fmi3Status fmi3EnterConfigurationMode (fmi3Instance instance) {
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state == StateMode::instantiated){
        fmuIns->state = StateMode::configurationMode;
        return fmi3OK;
    }else if(fmuIns->state == StateMode::stepMode){
        fmuIns->state = StateMode::reConfigurationMode;
        return fmi3OK;
    }
    fmuIns->errorMsg(__func__, "Cannot enter Configuration mode.");
    return fmi3Error;
}

fmi3Status fmi3ExitConfigurationMode (fmi3Instance instance){
    FMUInstance* fmuIns = static_cast<FMUInstance*>(instance);
    if(fmuIns->state == StateMode::configurationMode){
        fmuIns->state = StateMode::instantiated;
        return fmi3OK;
    }else if(fmuIns->state == StateMode::reConfigurationMode){
        fmuIns->state = StateMode::stepMode;
        return fmi3OK;
    }
    fmuIns->errorMsg(__func__, "Cannot exit Configuration mode.");
    return fmi3Error;
}

//===---------------------------------------------------------------------===//
// FMI3Functions: NOT IMPLEMENTED
//===---------------------------------------------------------------------===//

// TODO: Get Output Derivatives Not Supported
fmi3Status fmi3GetOutputDerivatives (fmi3Instance instance,
                                                const fmi3ValueReference valueReferences[],
                                                size_t nValueReferences,
                                                const fmi3Int32 orders[],
                                                fmi3Float64 values[],
                                                size_t nValues) {
    return unsupported(instance, __func__);
}

// TODO: Event Mode Not Supported
fmi3Status fmi3EnterEventMode (fmi3Instance instance) {
    return unsupported(instance, __func__);
}

// TODO: String type Not Supported
fmi3Status fmi3GetString (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3String values[],
                                      size_t nValues){
    return unsupported(instance, __func__);                                  
}
fmi3Status fmi3SetString (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3String values[],
                                      size_t nValues){
    return unsupported(instance, __func__);                                  
}

// TODO: Binary type Not Supported
fmi3Status fmi3GetBinary (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      size_t valueSizes[],
                                      fmi3Binary values[],
                                      size_t nValues){
    return unsupported(instance, __func__);                                 
}
fmi3Status fmi3SetBinary (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const size_t valueSizes[],
                                      const fmi3Binary values[],
                                      size_t nValues){
    return unsupported(instance, __func__);                                   
}

// TODO: Clock Not Supported
fmi3Status fmi3GetClock  (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      fmi3Clock values[]){
    return unsupported(instance, __func__);                                  
}
fmi3Status fmi3SetClock (fmi3Instance instance,
                                      const fmi3ValueReference valueReferences[],
                                      size_t nValueReferences,
                                      const fmi3Clock values[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3GetIntervalDecimal (fmi3Instance instance,
                                              const fmi3ValueReference valueReferences[],
                                              size_t nValueReferences,
                                              fmi3Float64 intervals[],
                                              fmi3IntervalQualifier qualifiers[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3GetIntervalFraction (fmi3Instance instance,
                                               const fmi3ValueReference valueReferences[],
                                               size_t nValueReferences,
                                               fmi3UInt64 counters[],
                                               fmi3UInt64 resolutions[],
                                               fmi3IntervalQualifier qualifiers[]){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3GetShiftDecimal (fmi3Instance instance,
                                           const fmi3ValueReference valueReferences[],
                                           size_t nValueReferences,
                                           fmi3Float64 shifts[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3GetShiftFraction (fmi3Instance instance,
                                            const fmi3ValueReference valueReferences[],
                                            size_t nValueReferences,
                                            fmi3UInt64 counters[],
                                            fmi3UInt64 resolutions[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3SetIntervalDecimal (fmi3Instance instance,
                                              const fmi3ValueReference valueReferences[],
                                              size_t nValueReferences,
                                              const fmi3Float64 intervals[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3SetIntervalFraction (fmi3Instance instance,
                                               const fmi3ValueReference valueReferences[],
                                               size_t nValueReferences,
                                               const fmi3UInt64 counters[],
                                               const fmi3UInt64 resolutions[]){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3SetShiftDecimal (fmi3Instance instance,
                                           const fmi3ValueReference valueReferences[],
                                           size_t nValueReferences,
                                           const fmi3Float64 shifts[]){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3SetShiftFraction (fmi3Instance instance,
                                            const fmi3ValueReference valueReferences[],
                                            size_t nValueReferences,
                                            const fmi3UInt64 counters[],
                                            const fmi3UInt64 resolutions[]){
    return unsupported(instance, __func__);                                   
}
fmi3Status fmi3EvaluateDiscreteStates (fmi3Instance instance){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3UpdateDiscreteStates (fmi3Instance instance,
                                                fmi3Boolean* discreteStatesNeedUpdate,
                                                fmi3Boolean* terminateSimulation,
                                                fmi3Boolean* nominalsOfContinuousStatesChanged,
                                                fmi3Boolean* valuesOfContinuousStatesChanged,
                                                fmi3Boolean* nextEventTimeDefined,
                                                fmi3Float64* nextEventTime){
    return unsupported(instance, __func__);                                   
}

// TODO: FMUState Serialization Not Supported
fmi3Status fmi3SerializedFMUStateSize (fmi3Instance instance,
                                                  fmi3FMUState FMUState,
                                                  size_t* size){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3SerializeFMUState (fmi3Instance instance,
                                                  fmi3FMUState FMUState,
                                                  fmi3Byte serializedState[],
                                                  size_t size){
    return unsupported(instance, __func__);                                    
}
fmi3Status fmi3DeserializeFMUState (fmi3Instance instance,
                                                  const fmi3Byte serializedState[],
                                                  size_t size,
                                                  fmi3FMUState* FMUState){
    return unsupported(instance, __func__);                                                 
}



// TODO: Dynamic Dependencies (Not Supported)
fmi3Status fmi3GetNumberOfVariableDependencies (fmi3Instance instance,
                                                           fmi3ValueReference valueReference,
                                                           size_t* nDependencies){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetVariableDependencies(fmi3Instance instance,
                                                   fmi3ValueReference dependent,
                                                   size_t elementIndicesOfDependent[],
                                                   fmi3ValueReference independents[],
                                                   size_t elementIndicesOfIndependents[],
                                                   fmi3DependencyKind dependencyKinds[],
                                                   size_t nDependencies){
    return unsupported(instance, __func__);
}



// TODO: Get Partial Derivatives
fmi3Status fmi3GetDirectionalDerivative (fmi3Instance instance,
                                                    const fmi3ValueReference unknowns[],
                                                    size_t nUnknowns,
                                                    const fmi3ValueReference knowns[],
                                                    size_t nKnowns,
                                                    const fmi3Float64 seed[],
                                                    size_t nSeed,
                                                    fmi3Float64 sensitivity[],
                                                    size_t nSensitivity){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetAdjointDerivative (fmi3Instance instance,
                                                const fmi3ValueReference unknowns[],
                                                size_t nUnknowns,
                                                const fmi3ValueReference knowns[],
                                                size_t nKnowns,
                                                const fmi3Float64 seed[],
                                                size_t nSeed,
                                                fmi3Float64 sensitivity[],
                                                size_t nSensitivity){
    return unsupported(instance, __func__);
}

//===---------------------------------------------------------------------===//
// FMI3Functions: NOT IMPLEMENTED : Model Exchange
//===---------------------------------------------------------------------===//
fmi3Instance fmi3InstantiateModelExchange (
    fmi3String                 instanceName,
    fmi3String                 instantiationToken,
    fmi3String                 resourcePath,
    fmi3Boolean                visible,
    fmi3Boolean                loggingOn,
    fmi3InstanceEnvironment    instanceEnvironment,
    fmi3LogMessageCallback     logMessage) {
    return nullptr;        
}


fmi3Status fmi3EnterContinuousTimeMode (fmi3Instance instance){
    return unsupported(instance, __func__);
}

fmi3Status fmi3CompletedIntegratorStep (fmi3Instance instance,
                                                   fmi3Boolean  noSetFMUStatePriorToCurrentPoint,
                                                   fmi3Boolean* enterEventMode,
                                                   fmi3Boolean* terminateSimulation){
    return unsupported(instance, __func__);
}

fmi3Status fmi3SetTime (fmi3Instance instance, fmi3Float64 time) {
    return unsupported(instance, __func__);
}

fmi3Status fmi3SetContinuousStates (fmi3Instance instance,
                                               const fmi3Float64 continuousStates[],
                                               size_t nContinuousStates){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetContinuousStateDerivatives (fmi3Instance instance,
                                                         fmi3Float64 derivatives[],
                                                         size_t nContinuousStates){
    return unsupported(instance, __func__);
}


fmi3Status fmi3GetEventIndicators (fmi3Instance instance,
                                              fmi3Float64 eventIndicators[],
                                              size_t nEventIndicators){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetContinuousStates (fmi3Instance instance,
                                               fmi3Float64 continuousStates[],
                                               size_t nContinuousStates){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetNominalsOfContinuousStates (fmi3Instance instance,
                                                         fmi3Float64 nominals[],
                                                         size_t nContinuousStates){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetNumberOfEventIndicators (fmi3Instance instance,
                                                      size_t* nEventIndicators){
    return unsupported(instance, __func__);
}

fmi3Status fmi3GetNumberOfContinuousStates (fmi3Instance instance,
                                                       size_t* nContinuousStates){
    return unsupported(instance, __func__);
}

//===---------------------------------------------------------------------===//
// FMI3Functions: NOT IMPLEMENTED : Schedule Execution
//===---------------------------------------------------------------------===//
fmi3Instance fmi3InstantiateScheduledExecution (
    fmi3String                     instanceName,
    fmi3String                     instantiationToken,
    fmi3String                     resourcePath,
    fmi3Boolean                    visible,
    fmi3Boolean                    loggingOn,
    fmi3InstanceEnvironment        instanceEnvironment,
    fmi3LogMessageCallback         logMessage,
    fmi3ClockUpdateCallback        clockUpdate,
    fmi3LockPreemptionCallback     lockPreemption,
    fmi3UnlockPreemptionCallback   unlockPreemption) {
    return nullptr;
}

fmi3Status fmi3ActivateModelPartition (fmi3Instance instance,
                                                  fmi3ValueReference clockReference,
                                                  fmi3Float64 activationTime){
    return unsupported(instance, __func__);
}