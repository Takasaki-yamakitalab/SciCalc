#include <iostream>
#include <string>
#include "../include/SciCalc/sci_calc.hpp"
#include "SciCalc/complex.hpp"
#include "SciCalc/core.hpp"

void print_help(char* cmd) {
    std::cout << "usage: " << cmd << " [option] ..." << std::endl;
    std::cout << "Options" << std::endl;
    std::cout << "-d dir\t: Specify the directory for the save data. Default: \".\" (current dir)" << std::endl;
    std::cout << "--dir dir\t: Specify the directory for the save data. Default: \".\" (current dir)" << std::endl;
    std::cout << "-h\t: " << "Show the usage." << std::endl;
    std::cout << "--help\t: " << "Show the usage." << std::endl;
    std::cout << "-m mode\t: Select mode (calc, matrix, expand, fact). Default: \"calc\"" << std::endl;
    std::cout << "--mode mode\t: Select mode (calc, matrix, expand, fact). Default: \"calc\"" << std::endl;
    std::cout << "-n\t: Do not create save data upon exiting." << std::endl;
    std::cout << "--no-save\t: Do not create save data upon exiting." << std::endl;
    std::cout << "-p path\t: Specify the path for the save data. Default: \"./.scicalcmem\"" << std::endl;
    std::cout << "--path path\t: Specify the path for the save data. Default: \"./.scicalcmem\"" << std::endl;
    std::cout << "-s\t: Show only the answer." << std::endl;
    std::cout << "--show-only-answer\t: Show only the answer." << std::endl;
}

enum MODE {
    MODE_CALC,
    MODE_MATRIX,
    MODE_EXPAND,
    MODE_FACT,
};

void calc_impl(sci_calc::SciCalc& calc, int mode, const std::string& formula) {
    if (mode == MODE_CALC) {
        sci_calc::Complex ans = calc.calc(formula);
        std::cout << (ans == 0.0 ? "0" : calc.to_string_g(ans)) << std::endl;
        return;
    }
    if (mode == MODE_MATRIX) {
        std::cout << calc.calc_matrix(formula) << std::endl;
        return;
    }
    if (mode == MODE_EXPAND) {
        std::cout << calc.expand(formula) << std::endl;
        return;
    }
    if (mode == MODE_FACT) {
        std::cout << calc.factorize(formula) << std::endl;
        return;
    }
}

int main(int argc, char* argv[]) {
    std::string path = "./.scicalcmem";
    std::vector<std::string> inputs;
    bool auto_save = true;
    bool simple_ui = false;
    int mode = 0;
    for (int i = 1; i < argc; i++) {
        if (i < argc - 1 && (std::string(argv[i]) == "-d" || std::string(argv[i]) == "--dir")) {
            path = std::string(argv[++i]) + std::string("/") + path;
            continue;
        }
        if (std::string(argv[i]) == "-h" || std::string(argv[i]) == "--help") {
            print_help(argv[0]);
            return 0;
        }
        if (i < argc - 1 && (std::string(argv[i]) == "-m" || std::string(argv[i]) == "--mode")) {
            i++;
            if (std::string(argv[i]) == "calc") mode = MODE_CALC;
            if (std::string(argv[i]) == "matrix") mode = MODE_MATRIX;
            if (std::string(argv[i]) == "expand") mode = MODE_EXPAND;
            if (std::string(argv[i]) == "fact") mode = MODE_FACT;
            continue;
        }
        if (std::string(argv[i]) == "-n" || std::string(argv[i]) == "--no-save") {
            auto_save = false;
            continue;
        }
        if (i < argc - 1 && (std::string(argv[i]) == "-p" || std::string(argv[i]) == "--path")) {
            path = argv[++i];
            continue;
        }
        if (std::string(argv[i]) == "-s" || std::string(argv[i]) == "--show-only-answer") {
            simple_ui = true;
            continue;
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
            if (!simple_ui) {
                std::cout << "> " << str << std::endl;
                std::cout << "ans: ";
            }
            calc_impl(calculator, mode, str);
        }
        return 0;
    }
    std::string buff;
    while (1) {
        if (!simple_ui) std::cout << "input formula (or type 'exit' or 'end' to exit).:" << std::endl;
        std::cout << ">> ";
        std::cin >> buff;
        if (buff == "end" || buff == "exit") break;
        std::cout << "ans: ";
        calc_impl(calculator, mode, buff);
    }
    return 0;
}
