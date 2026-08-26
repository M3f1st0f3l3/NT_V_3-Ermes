#!/bin/bash
 /opt/homebrew/bin/cmake --build build/ --config Debug --target all -j 14
 rm To_delete_later
 rm criticality_of_process
 g++ -std=c++17 run.cpp -o runcpp
 ./runcpp
 mv decay_data results
 mv Iteration_data results
 cp log results
 cp output.txt results
 cp criticality_of_process results
 rm log criticality_of_process
