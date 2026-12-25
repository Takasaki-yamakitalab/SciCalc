#pragma once

#include <cstdint>

namespace sci_calc {

enum OPE_TYPE { OP_NEQ, OP_GEQ, OP_LEQ, OP_EQ, OP_GT, OP_LT, OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_POW, OP_END };
enum NODE_TYPE { ND_NUM, ND_OPE, ND_VAR, ND_MATH_FUNC, ND_SPECIAL_FUNC, ND_ASSIGN, ND_IFELSE, ND_MATRIX, ND_END };
enum ANGULAR_UNIT_TYPE { RADIAN, DEGREE, GRADIAN };

constexpr int DEFAULT_INTEGRAL_N = 0x100000;

constexpr uint32_t OPTIMIZER_NONE = 0;
constexpr uint32_t OPTIMIZER_CONST_FOLDING = 1 << 0;
constexpr uint32_t OPTIMIZER_CONST_PROPAGATION = 1 << 1;
constexpr uint32_t OPTIMIZER_ALGEBRAIC_SIMPLIFICATION = 1 << 2;
constexpr uint32_t OPTIMIZER_COMBINE_LIKE_TERMS = 1 << 3;
constexpr uint32_t OPTIMIZER_EXPAND_MATRIX = 1 << 4;

constexpr uint32_t OPTIMIZER_ALL = 0xFFFFFFFF;

constexpr uint32_t OPTIMIZER_DEFAULT = OPTIMIZER_CONST_FOLDING + OPTIMIZER_CONST_PROPAGATION +
                                       OPTIMIZER_ALGEBRAIC_SIMPLIFICATION + OPTIMIZER_COMBINE_LIKE_TERMS +
                                       OPTIMIZER_EXPAND_MATRIX;

constexpr double CONST_PI = 3.141592653589793238462643383279502884;
constexpr double CONST_2PI = 2.0 * CONST_PI;
constexpr double CONST_PI_2 = CONST_PI / 2.0;
constexpr double CONST_E = 2.718281828459045235360287471352;

extern const char OP_LIST[OP_END][3];

}  // namespace sci_calc
