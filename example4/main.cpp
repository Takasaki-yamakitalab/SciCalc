#include <iostream>
#include "../include/SciCalc/sci_calc.hpp"

int main(void) {
    sci_calc::CMatrix A(3, 3);
    A(0, 0) = 1;
    A(0, 1) = 2;
    A(0, 2) = 3;
    A(1, 0) = 4;
    A(1, 1) = 5;
    A(1, 2) = 6;
    A(2, 0) = 7;
    A(2, 1) = 8;
    A(2, 2) = 9;
    std::cout << A << std::endl;
    std::cout << A - 1.0 << std::endl;
    sci_calc::CMatrix Q, R;
    sci_calc::CMatrix::qr_decomposition(A, Q, R);
    std::cout << Q << std::endl;
    std::cout << R << std::endl;
    sci_calc::SciCalc calc(".scicalcmem");
    std::string buff;
    while(1) {
        std::cout << "input matrix (or type 'exit' or 'end' to exit).:" << std::endl;
        std::cout << ">> ";
        std::cin >> buff;
        if (buff == "end" || buff == "exit") break;
        std::cout << calc.calc_matrix(buff) << std::endl;
    }
    return 0;
}
