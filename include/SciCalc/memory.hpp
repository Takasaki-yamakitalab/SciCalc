#pragma once

#include <string>
#include "./complex.hpp"

namespace sci_calc {

struct Memory {
    std::string name;
    Complex value;
    Memory(std::string name, Complex v);
};

}  // namespace sci_calc
