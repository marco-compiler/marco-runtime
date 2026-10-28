#ifndef MARCO_RUNTIME_FMI3_FMI3_H
#define MARCO_RUNTIME_FMI3_FMI3_H

#include "marco/Runtime/Modeling/IndexSet.h"
#include "marco/Runtime/FMI3/fmi3PlatformTypes.h"
#include "marco/Runtime/FMI3/fmi3Functions.h"
#include "marco/Runtime/FMI3/fmi3FunctionTypes.h"
#include "marco/Runtime/FMI3/Solver.h"

#include <cstdint>
#include <vector>
#include <set>
#include <map>

namespace marco::fmi3 {
class FMUInstance; 

typedef enum {
    instantiated,
    initializationMode,
    configurationMode,
    reConfigurationMode,
    stepMode,
    terminated
} StateMode;


struct SavedBool {
    fmi3Boolean value;
};

class FMUState {
    fmi3Float64 time;
    // FMUInstance
    StateMode state;
    std::unique_ptr<bool[]> changed;
    fmi3Boolean isChanged;
    FMUSimulationInfo simulationInfo;
    bool icEnd;
    bool dynEnd;

    // Variables
    std::vector<fmi3Float64*> float_ptrs;
    std::vector<size_t> float_sizes;
    std::vector<fmi3Float64> float_values;
    std::vector<fmi3Int64*> int_ptrs;
    std::vector<size_t> int_sizes;
    std::vector<fmi3Int64> int_values;
    std::vector<fmi3Boolean*> bool_ptrs;
    std::vector<size_t> bool_sizes;
    std::vector<SavedBool> bool_values;
public:
    void init(size_t num_floats, size_t float_size, size_t num_ints, size_t int_size, size_t num_bools, size_t bool_size);
    bool getState(FMUInstance* instance);
    bool setState(FMUInstance* instance);
    bool loadState(const std::vector<fmi3ValueReference> &floats, const std::vector<fmi3ValueReference> &ints, const std::vector<fmi3ValueReference> &bools);
    bool saveState(const std::vector<fmi3ValueReference> &floats, const std::vector<fmi3ValueReference> &ints, const std::vector<fmi3ValueReference> &bools);

};
} // namespace marco::fmi3

namespace marco::fmi3 {
// FMUInfo stores the static info of the FMU (variables, num of instances)
struct FMUInfo {
    bool initialized = false;
    size_t numFMUInstances = 0;
    size_t realBitWidth = 0;
    size_t integerBitWidth = 0;
    size_t totalNumOfVariables = 0;
    std::vector<fmi3ValueReference> floats;
    std::vector<fmi3ValueReference> ints;
    std::vector<fmi3ValueReference> bools;
    // map to the vr to the relative index in its type vector
    std::map<fmi3ValueReference, size_t> indices;
};
}

namespace marco::fmi3 {

class FMUInstance {
    fmi3String instanceName{nullptr};
    fmi3String instantiationToken{nullptr};
    fmi3InstanceEnvironment instanceEnv{nullptr};
    fmi3LogMessageCallback instanceLogger{nullptr};
    FMUState* fmuState{nullptr};
public:
    static FMUInfo &getFMUInfo();
    FMUInstance(fmi3String name, fmi3String token, fmi3InstanceEnvironment env, fmi3LogMessageCallback logger, fmi3Boolean log);
    void updateChanges();
    void changeVariable(fmi3ValueReference vr);
    void logMsg(fmi3Status status, fmi3String category, fmi3String msg);
    void errorMsg(fmi3String functionName, fmi3String msg);
    void functionErrMsg(fmi3String msg);
    void terminate();
    ~FMUInstance();
private:
    // if the instanceName is created by strdup
    bool createdName;
public:
    StateMode state;
    fmi3Boolean logOn;
    Solver* solver{nullptr};
    std::unique_ptr<bool[]> changed;
    fmi3Boolean isChanged = false;
    // std::set<fmi3ValueReference> changed;
    bool icEnd = true;
    bool dynEnd = true;
};
} // namespace marco::fmi3

//===---------------------------------------------------------------------===//
// Functions exported by the fmi3 library
//===---------------------------------------------------------------------===//

extern "C" {
    // Test Function
    bool FMI3();
}


//===---------------------------------------------------------------------===//
// Functions defined inside the module of the compiled model
//===---------------------------------------------------------------------===//

extern "C" {

/// Returns true if the model beeing simulated has a specified default start
/// time.
bool hasExperimentStartTime();

/// Returns true if the model beeing simulated has a specified default end time.
bool hasExperimentEndTime();

/// Gets the specified default start time of the simulation.
/// `bool hasExperimentStartTime()` must be checked before calling this
/// function.
double getExperimentStartTime();

/// Gets the specified default end time of the simulation.
/// `bool hasExperimentEndTime()` must be checked before calling this function.
double getExperimentEndTime();

/// Get the current time of the simulation.
double getTime();

/// Set the current time of the simulation.
void setTime(double startTime);

/// Get the name of the compiled Modelica model.
char *getModelName();

/// Get the instantiation token of the compiled Modelica model fmu.
char *getInstantiationToken();

/// Get the bitwidth of real type
int64_t getRealBitWidth();

/// Get the bitwidth of integer type
int64_t getIntegerBitWidth();

/// Get the number of variables of the model that is being simulated.
int64_t getNumOfVariables();

/// Get the size of a variable.
size_t getVariableSize(int64_t var);

/// Get the value of a Float variable.
bool getFloatVariableValue(int64_t vr, const void* allocated, const void* aligned, size_t offset, size_t size, size_t stride);

/// Set the value of a Float variable.
bool setFloatVariableValue(int64_t vr, const void* allocated, const void* aligned, size_t offset, size_t size, size_t stride);

/// Get the number of Float variables.
size_t getTotalNumOfFloatVariable();

/// Get the total size of Float variables.
size_t getTotalSizeOfFloatVariable();

/// Check if the variable is of Float type
bool isFloatVariable(int64_t vr);

/// Get the value of a Integer variable.
bool getIntegerVariableValue(int64_t vr, const void* allocated, const void* aligned, size_t offset, size_t size, size_t stride);
/// Set the value of a Integer variable.
bool setIntegerVariableValue(int64_t vr, const void* allocated, const void* aligned, size_t offset, size_t size, size_t stride);

/// Get the number of Integer variables.
size_t getTotalNumOfIntegerVariable();

/// Get the total size of Integer variables.
size_t getTotalSizeOfIntegerVariable();

/// Check if the variable is of Integer type
bool isIntegerVariable(int64_t vr);

/// Get the value of a Boolean variable.
bool getBooleanVariableValue(int64_t var, const bool* allocated, const bool* aligned, size_t offset, size_t size, size_t stride);

/// Set the value of a Boolean variable.
bool setBooleanVariableValue(int64_t var, const bool* allocated, const bool* aligned, size_t offset, size_t size, size_t stride);

/// Get the number of Boolean variables.
size_t getTotalNumOfBooleanVariable();

/// Get the total size of Boolean variables.
size_t getTotalSizeOfBooleanVariable();

/// Check if the variable is of Boolean type
bool isBooleanVariable(int64_t vr);

/// Check if the variable has start value
bool hasStart(int64_t vr);

/// Check if the variable is an Input
bool isInput(int64_t vr);

/// Given the index of a variable, get the index of its derivative, if any.
/// If the variable has no derivative, the value -1 is returned.
int64_t getDerivative(int64_t var);

/// Initialize the simulation.
void init();

/// Deinitialize the simulation.
void deinit();

/// Callback function for the beginning 'initial conditions' model solution.
void icModelBegin();

/// Callback function for the beginning of the 'initial conditions' model
/// processing.
void icModelEnd();

/// Callback function for the end of the 'initial conditions' model
/// processing.
void solveICModel();

/// Callback function for the beginning of the 'main' model processing.
void dynamicModelBegin();

/// Callback function for the end of the 'main' model processing.
void dynamicModelEnd();

/// update the dependent variables after a change
void updateVariables(const bool* allocated, const bool* aligned, size_t offset, size_t size, size_t stride);
}

#endif // MARCO_RUNTIME_FMI3_FMI3_H
