# ===========================
# Simulateur FER (ex SC_PolarDecFreqDomainFER_Sim)
# Lié statiquement à libNbScFFTdec (cible NbScFFTdec_static)
# ===========================

# Keep all build artifacts in the root CMake build directory.
set(SIM_OUTPUT_DIR ${CMAKE_BINARY_DIR})

# ===========================
# Dependencies
# ===========================
find_package(Threads REQUIRED)
# AppleClang ne fournit pas libomp : on utilise celle de Homebrew (brew install libomp)
if(APPLE AND NOT DEFINED OpenMP_ROOT)
  execute_process(
    COMMAND brew --prefix libomp
    OUTPUT_VARIABLE OpenMP_ROOT
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET
  )
endif()
find_package(OpenMP REQUIRED)

# ===========================
# Source setup
# ===========================

file(GLOB_RECURSE SIM_SRC_FILES "${CMAKE_CURRENT_SOURCE_DIR}/source/*.cpp")

set(SIM_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/include)

# Canal CCSK (modulation, AWGN rapide, corrélation directe / FFT), porté de LDPC_NB_decoder_x86
add_library(ccsk_channel OBJECT
    channel/AWGNFast.cpp channel/CCSKChannel.cpp channel/CCSKCorrelator.cpp channel/CCSKSequences.cpp
)
target_include_directories(ccsk_channel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/channel)

# ===========================
# Sim2
# ===========================
add_executable(Sim2 ${SIM_SRC_FILES} ${CMAKE_CURRENT_SOURCE_DIR}/decoders_simulator.cpp)
target_include_directories(Sim2 PUBLIC ${SIM_INCLUDE_DIRS})
target_compile_definitions(Sim2 PRIVATE SIMULATOR_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(Sim2 PRIVATE Threads::Threads OpenMP::OpenMP_CXX ccsk_channel NbScFFTdec)

set_target_properties(Sim2 PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${SIM_OUTPUT_DIR}
  BUILD_RPATH "$ORIGIN"
  INSTALL_RPATH "$ORIGIN"
)
