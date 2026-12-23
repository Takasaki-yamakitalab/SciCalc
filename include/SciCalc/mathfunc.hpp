#pragma once

#include <string>
#include <functional>
#include "./complex.hpp"

namespace sci_calc {

struct MathFunc {
    std::string name;
    std::function<Complex(Complex)> calc;
    MathFunc(std::string name, std::function<Complex(Complex)> f);
};

}  // namespace sci_calc
