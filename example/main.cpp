#include <iostream>
#include <string>
#include "../include/SciCalc/sci_calc.hpp"

void print_help(char* cmd) {
    std::cout << "usage: " << cmd << " [option] ..." << std::endl;
    std::cout << "Options" << std::endl;
    std::cout << "-h\t: " << "Show the usage." << std::endl;
    std::cout << "--help\t: " << "Show the usage." << std::endl;
    std::cout << "-p path\t: Specify the path for the save data. Default: \"./.scicalcmem\"" << std::endl;
    std::cout << "--path path\t: Specify the path for the save data. Default: \"./.scicalcmem\"" << std::endl;
    std::cout << "-d dir\t: Specify the directory for the save data. Default: \".\" (current dir)" << std::endl;
    std::cout << "--dir dir\t: Specify the directory for the save data. Default: \".\" (current dir)" << std::endl;
    std::cout << "-n\t: Do not create save data upon exiting." << std::endl;
    std::cout << "--no-save\t: Do not create save data upon exiting." << std::endl;
}

int main(int argc, char* argv[]) {
    std::string path = "./.scicalcmem";
    std::vector<std::string> inputs;
    bool auto_save = true;
    for (int i = 1; i < argc; i++) {
        if (i < argc - 1 && (std::string(argv[i]) == "-p" || std::string(argv[i]) == "--path")) {
            path = argv[++i];
            continue;
        }
        if (i < argc - 1 && (std::string(argv[i]) == "-d" || std::string(argv[i]) == "--dir")) {
            path = std::string(argv[++i]) + std::string("/") + path;
            continue;
        }
        if (std::string(argv[i]) == "-n" || std::string(argv[i]) == "--no-save") {
            auto_save = false;
            continue;
        }
        if (std::string(argv[i]) == "-h" || std::string(argv[i]) == "--help") {
            print_help(argv[0]);
            return 0;
        }
        inputs.push_back(argv[i]);
    }
#ifdef DEBUG
    sci_calc::SciCalc calculator(true, path, auto_save);
#else
    sci_calc::SciCalc calculator(path, auto_save);
#endif
    if (inputs.size() != 0) {
        for (auto str : inputs) {
            if (str == "end" || str == "exit") break;
            sci_calc::Complex ans = calculator.calc(str);
            std::cout << "> " << str << std::endl;
            std::cout << "ans: " << (ans == 0.0 ? "0" : calculator.to_string_g(ans)) << std::endl;
        }
        return 0;
    }
    std::string buff;
    while (1) {
        std::cout << "input formula (or type 'exit' or 'end' to exit).:" << std::endl;
        std::cout << ">> ";
        std::cin >> buff;
        if (buff == "end" || buff == "exit") break;
        sci_calc::Complex ans = calculator.calc(buff);
        std::cout << "ans:" << std::endl;
        std::cout << "    " << (ans == 0.0 ? "0" : calculator.to_string_g(ans)) << std::endl;
    }
    return 0;
}
