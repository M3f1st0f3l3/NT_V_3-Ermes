#include <iostream>
#include <unistd.h> // For chdir, getcwd
#include <limits.h> // For PATH_MAX

int main() {
    char currentDir[PATH_MAX];

    if (getcwd(currentDir, sizeof(currentDir)) != nullptr) {
        std::cout << "Current directory: " << currentDir << std::endl;
    } else {
        std::cerr << "Failed to get current directory." << std::endl;
    }
    
    return 0;
}

