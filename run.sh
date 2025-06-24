#!/bin/bash
 /Applications/CLion.app/Contents/bin/cmake/mac/aarch64/bin/cmake --build /Users/antoniocicchella/Programs/Codes/C++/NT_V_2/cmake-build-debug --target MyProject -j 6
 /Applications/CLion.app/Contents/bin/cmake/mac/aarch64/bin/cmake --build /Users/antoniocicchella/Programs/Codes/C++/NT_V_2/cmake-build-debug --target MyProject2 -j 6
 g++ -std=c++17 runner_test.cpp -o runner_test
 ./runner_test
 mv decay_data results
 mv Iteration_data results

