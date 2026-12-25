#include "../include/SciCalc/mathfunc.hpp"

namespace sci_calc {

MathFunc::MathFunc(std::string n, std::function<Complex(Complex)> f) : name(n), calc(f) {}

}  // namespace sci_calc
