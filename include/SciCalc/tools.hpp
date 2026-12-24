#pragma once

#include <unordered_map>
#include "./complex.hpp"
#include "./matrix.hpp"
#include "./memory.hpp"
#include "./node.hpp"
#include "./originalfunc.hpp"

namespace sci_calc {

int64_t get_raw(double x);
double raw2double(int64_t raw);
void saveString(std::ostream& os, const std::string& str);
std::string loadString(std::istream& is);
void saveComplex(std::ostream& os, const Complex& c);
Complex loadComplex(std::istream& is);
void saveCMatrix(std::ostream& os, const CMatrix& mat);
CMatrix loadCMatrix(std::istream& is);
void saveNode(std::ostream& os, const Node& node);
NodePtr loadNode(std::istream& is, const uint32_t version);
void saveOriginalFunctions(std::ostream& os, const std::unordered_map<int, OriginalFunc>& func);
void saveOriginalFunc(std::ostream& os, const OriginalFunc& func);
std::unordered_map<int, OriginalFunc> loadOriginalFunctions(std::istream& is);
OriginalFunc loadOriginalFunc(std::istream& is, const uint32_t version);
void saveMemory(std::ostream& os, const Memory& mem);
void saveMemories(std::ostream& os, const std::vector<Memory>& mems);
Memory loadMemory(std::istream& is);
std::vector<Memory> loadMemories(std::istream& is);
void saveMatrixMemory(std::ostream& os, const std::unordered_map<int, CMatrix>& mat);
std::unordered_map<int, CMatrix> loadMatrixMemory(std::istream& is);
void formatMemories(std::vector<Memory>& mems);
bool is_alphabet(const char c);
bool is_operator(const char c);
bool is_open_bracket(const char c);
bool is_close_bracket(const char c);
bool is_bracket(const char c);
bool ends_with_alphabet(const std::string& buff);
bool ends_with_operator(const std::string& buff);
bool ends_with_open_bracket(const std::string& buff);
bool ends_with_close_bracket(const std::string& buff);
bool ends_with_bracket(const std::string& buff);
bool ends_with_delimiter(const std::string& buff);
bool ends_with(const std::string& buff, const char c);
Complex convert2radian(Complex x, int unit);
Complex convert2degree(Complex x, int unit);
Complex convert2gradian(Complex x, int unit);
Complex convert_angular_unit(Complex x, int unit, int dst_unit);
std::string to_string_g(const double value, const int precision = 12);
std::string to_string_g(const Complex value, const int precision = 12, const bool use_break = true);

// tools_csv.cpp
std::vector<std::vector<std::string>> read_csv(const std::string& fname);
int write_csv(const std::string& fname, const std::vector<std::vector<std::string>>& dat);

}  // namespace sci_calc
