#pragma once

#include <complex>

namespace sci_calc {

using Complex = std::complex<double>;

struct ComplexHash {
    size_t operator()(const Complex& p) const {
        return std::hash<double>()(p.real()) ^ (std::hash<double>()(p.imag()));
    }
};

}  // namespace sci_calc
