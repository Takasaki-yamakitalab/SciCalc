#include <stdexcept>
#include <iostream>
#include <string>
#include <CppTools/cpp_tools_binary.hpp>
#include "../include/SciCalc/core.hpp"

namespace sci_calc {
int64_t get_raw(double x) {
    double* p = &x;
    return *(int64_t*)p;
}
double raw2double(int64_t raw) {
    int64_t* p = &raw;
    return *(double*)p;
}

void saveString(std::ostream& os, const std::string& str) {
    cpp_tools::writeBinary(os, static_cast<uint32_t>(str.size()));
    for (size_t i = 0; i < str.size(); i++) {
        cpp_tools::writeBinary(os, static_cast<char>(str[i]));
    }
}
std::string loadString(std::istream& is) {
    uint32_t str_size;
    cpp_tools::readBinary(is, str_size);
    if (str_size > 1000000) throw std::runtime_error("Too long string");
    std::string str;
    for (size_t i = 0; i < str_size; i++) {
        char c;
        cpp_tools::readBinary(is, c);
        str += c;
    }
    return str;
}
void saveComplex(std::ostream& os, const Complex& c) {
    cpp_tools::writeBinary(os, c.real());
    cpp_tools::writeBinary(os, c.imag());
}
Complex loadComplex(std::istream& is) {
    double real, imag;
    cpp_tools::readBinary(is, real);
    cpp_tools::readBinary(is, imag);
    return {real, imag};
}
void saveCMatrix(std::ostream& os, const CMatrix& mat) {
    cpp_tools::writeBinary(os, (int32_t)mat.rows());
    cpp_tools::writeBinary(os, (int32_t)mat.cols());
    for (int i = 0; i < mat.rows() * mat.cols(); i++) {
        saveComplex(os, mat[i]);
    }
}
CMatrix loadCMatrix(std::istream& is) {
    int32_t rows, cols;
    cpp_tools::readBinary(is, rows);
    cpp_tools::readBinary(is, cols);
    CMatrix ret(rows, cols);
    for (int i = 0; i < rows * cols; i++) {
        ret[i] = loadComplex(is);
    }
    return ret;
}

void saveNode(std::ostream& os, const Node& node) {
    cpp_tools::writeBinary(os, node.type);
    cpp_tools::writeBinary(os, static_cast<int32_t>(node.id));
    saveComplex(os, node.value);
    cpp_tools::writeBinary(os, static_cast<int32_t>(node.shape[0]));
    cpp_tools::writeBinary(os, static_cast<int32_t>(node.shape[1]));
    uint32_t children_num = static_cast<uint32_t>(node.children.size());
    cpp_tools::writeBinary(os, children_num);
    for (const auto& child : node.children) {
        if (!child) throw std::runtime_error("Null child node");
        saveNode(os, *child);
    }
}

NodePtr loadNode(std::istream& is, const uint32_t version) {
    auto node = std::make_unique<Node>();
    cpp_tools::readBinary(is, node->type);
    int32_t id;
    cpp_tools::readBinary(is, id);
    node->id = id;
    node->value = loadComplex(is);
    int32_t rows = 1;
    int32_t cols = 1;
    if (version >= 2) {
        cpp_tools::readBinary(is, rows);
        cpp_tools::readBinary(is, cols);
    }
    node->shape[0] = rows;
    node->shape[1] = cols;
    uint32_t children_num;
    cpp_tools::readBinary(is, children_num);
    if (children_num > 1000000) throw std::runtime_error("Too many children");
    node->children.reserve(children_num);
    for (uint32_t i = 0; i < children_num; i++) {
        node->children.emplace_back(loadNode(is, version));
    }
    node->hash = SciCalc::node_hash(node.get());
    return node;
}

void saveOriginalFunc(std::ostream& os, const OriginalFunc& func) {
    if (!func.content) throw std::invalid_argument("Null root node");

    saveString(os, func.name);

    const uint32_t VAR_ID_SIZE = static_cast<uint32_t>(func.var_id.size());
    cpp_tools::writeBinary(os, VAR_ID_SIZE);
    for (const int& i : func.var_id) {
        cpp_tools::writeBinary(os, static_cast<int32_t>(i));
    }

    saveNode(os, *func.content);
}

void saveOriginalFunctions(std::ostream& os, const std::unordered_map<int, OriginalFunc>& functions) {
    constexpr uint32_t MAGIC = 0x41535442;  // ASTB
    constexpr uint32_t VERSION = 2;

    cpp_tools::writeBinary(os, MAGIC);
    cpp_tools::writeBinary(os, VERSION);

    const uint32_t FUNC_SIZE = static_cast<uint32_t>(functions.size());
    cpp_tools::writeBinary(os, FUNC_SIZE);

    for (auto& func : functions) {
        cpp_tools::writeBinary(os, static_cast<int32_t>(func.first));
        saveOriginalFunc(os, func.second);
    }
}

OriginalFunc loadOriginalFunc(std::istream &is, const uint32_t version) {
    std::string name = loadString(is);

    uint32_t var_id_size;
    cpp_tools::readBinary(is, var_id_size);
    if (var_id_size > 1000000) throw std::runtime_error("Too long var_id");
    std::vector<int> var_id;
    for (size_t i = 0; i < var_id_size; i++) {
        int32_t id;
        cpp_tools::readBinary(is, id);
        var_id.push_back(id);
    }

    return OriginalFunc(name, var_id, loadNode(is, version));
}

std::unordered_map<int, OriginalFunc> loadOriginalFunctions(std::istream& is) {
    uint32_t magic, version;
    cpp_tools::readBinary(is, magic);
    cpp_tools::readBinary(is, version);
    if (magic != 0x41535442) throw std::runtime_error("invalid AST file");
    if (version != 1 && version != 2) throw std::runtime_error("Unsupported AST version");

    uint32_t func_size;
    cpp_tools::readBinary(is, func_size);
    if (func_size > 1000000) throw std::runtime_error("Too many functions");

    std::unordered_map<int, OriginalFunc> ret;
    for (size_t i = 0; i < func_size; i++) {
        int32_t id;
        cpp_tools::readBinary(is, id);
        ret[id] = loadOriginalFunc(is, version);
    }
    return ret;
}

void saveMemory(std::ostream& os, const Memory& mem) {
    saveString(os, mem.name);
    saveComplex(os, mem.value);
}

void saveMemories(std::ostream& os, const std::vector<Memory>& mems) {
    constexpr uint32_t MAGIC = 0x4D454D42;  // MEMB
    constexpr uint32_t VERSION = 1;
    cpp_tools::writeBinary(os, MAGIC);
    cpp_tools::writeBinary(os, VERSION);

    const uint32_t NUM_MEMORIES = static_cast<uint32_t>(mems.size());
    if (NUM_MEMORIES > 1000000) throw std::runtime_error("Too many memories");
    cpp_tools::writeBinary(os, NUM_MEMORIES);
    for (auto& m : mems) {
        saveMemory(os, m);
    }
}

Memory loadMemory(std::istream& is) {
    std::string name = loadString(is);
    Complex value = loadComplex(is);
    return Memory(name, value);
}

std::vector<Memory> loadMemories(std::istream& is) {
    uint32_t magic, version;
    cpp_tools::readBinary(is, magic);
    cpp_tools::readBinary(is, version);
    if (magic != 0x4D454D42) throw std::runtime_error("invalid MEM file");
    if (version != 1) throw std::runtime_error("Unsupported MEM version");

    uint32_t num_memories;
    cpp_tools::readBinary(is, num_memories);
    if (num_memories > 1000000) throw std::runtime_error("Too many memories");
    std::vector<Memory> ret;
    for (size_t i = 0; i < num_memories; i++) {
        ret.push_back(loadMemory(is));
    }
    return ret;
}

void saveMatrixMemory(std::ostream& os, const std::unordered_map<int, CMatrix>& mems) {
    constexpr uint32_t MAGIC = 0x4D415442;  // MATB
    constexpr uint32_t VERSION = 1;
    cpp_tools::writeBinary(os, MAGIC);
    cpp_tools::writeBinary(os, VERSION);

    const uint32_t NUM_MEMORIES = static_cast<uint32_t>(mems.size());
    if (NUM_MEMORIES > 1000000) throw std::runtime_error("Too many memories");
    cpp_tools::writeBinary(os, NUM_MEMORIES);
    for (auto& m : mems) {
        cpp_tools::writeBinary(os, static_cast<int32_t>(m.first));
        saveCMatrix(os, m.second);
    }
}
std::unordered_map<int, CMatrix> loadMatrixMemory(std::istream& is) {
    uint32_t magic, version;
    cpp_tools::readBinary(is, magic);
    cpp_tools::readBinary(is, version);
    if (magic != 0x4D415442) throw std::runtime_error("invalid MAT file");
    if (version != 1) throw std::runtime_error("Unsupported MAT version");

    uint32_t num_memories;
    cpp_tools::readBinary(is, num_memories);
    if (num_memories > 1000000) throw std::runtime_error("Too many memories");
    std::unordered_map<int, CMatrix> ret;
    for (size_t i = 0; i < num_memories; i++) {
        int32_t index;
        cpp_tools::readBinary(is, index);
        ret[index] = loadCMatrix(is);
    }
    return ret;
}

void formatMemories(std::vector<Memory>& mems) {
    for (auto it = mems.begin(); it != mems.end(); ) {
        if ('0' <= it->name[0] && it->name[0] <= '9') {
            it = mems.erase(it);
            continue;
        }
        bool del = false;
        for (const char& c : it->name) {
            if ('a' <= c && c <= 'z' ||
                'A' <= c && c <= 'Z' ||
                '0' <= c && c <= '9' ||
                c == '_' || c == '~') continue;
            del = true;
            break;
        }
        if (del) it = mems.erase(it);
        else it++;
    }
}

bool is_alphabet(const char c) {
    if ('a' <= c && c <= 'z' || 'A' <= c && c <= 'Z') return true;
    return false;
}
bool is_operator(const char c) {
    if (c == '+' ||
        c == '-' ||
        c == '*' ||
        c == '/' ||
        c == '^' ||
        c == ':' ||
        c == '=' ||
        c == '?' ||
        c == '!' ||
        c == '&') {
        return true;
    }
    return false;
}
bool is_open_bracket(const char c) {
    if (c == '(' ||
        c == '{' ||
        c == '[') {
        return true;
    }
    return false;
}
bool is_close_bracket(const char c) {
    if (c == ')' ||
        c == '}' ||
        c == ']') {
        return true;
    }
    return false;
}
bool is_bracket(const char c) {
    if (is_open_bracket(c) || is_close_bracket(c)) return true;
    return false;
}
bool ends_with_alphabet(const std::string& buff) {
    if (buff.size() == 0) return false;
    return is_alphabet(buff.back());
}
bool ends_with_operator(const std::string& buff) {
    if (buff.size() == 0) return false;
    return is_operator(buff.back());
}
bool ends_with_open_bracket(const std::string& buff) {
    if (buff.size() == 0) return false;
    return is_open_bracket(buff.back());
}
bool ends_with_close_bracket(const std::string& buff) {
    if (buff.size() == 0) return false;
    return is_close_bracket(buff.back());
}
bool ends_with_bracket(const std::string& buff) {
    if (buff.size() == 0) return false;
    return is_bracket(buff.back());
}
bool ends_with_delimiter(const std::string& buff) {
    if (buff.size() == 0 ||
        ends_with_bracket(buff) ||
        ends_with_operator(buff)) {
        return true;
    }
    return false;
}
bool ends_with(const std::string& buff, const char c) {
    if (buff.size() == 0) return false;
    return buff.back() == c;
}
Complex convert2radian(Complex x, int unit) {
    if (unit == RADIAN) return x;
    if (unit == DEGREE) return x * CONST_PI / 180.0;
    if (unit == GRADIAN) return x * CONST_PI / 200.0;
    return x;
}
Complex convert2degree(Complex x, int unit) {
    if (unit == RADIAN) return x * 180.0 / CONST_PI;
    if (unit == DEGREE) return x;
    if (unit == GRADIAN) return x * 9.0 / 10.0;
    return x;
}
Complex convert2gradian(Complex x, int unit) {
    if (unit == RADIAN) return x * 200.0 / CONST_PI;
    if (unit == DEGREE) return x * 10.0 / 9.0;
    if (unit == GRADIAN) return x;
    return x;
}
Complex convert_angular_unit(Complex x, int unit, int dst_unit) {
    if (unit == dst_unit) return x;
    if (dst_unit == RADIAN) return convert2radian(x, unit);
    if (dst_unit == DEGREE) return convert2degree(x, unit);
    if (dst_unit == GRADIAN) return convert2gradian(x, unit);
    return x;
}
std::string to_string_g(const double value, const int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, value);
    return std::string(buf);
}
std::string to_string_g(const Complex value, const int precision, const bool use_break) {
    double arg = std::abs(std::arg(value));

    bool only_real = false;

    std::string real;
    if (value.imag() == 0.0 || std::isnan(value.real()) || std::isnan(value.imag())) only_real = true;
    if (arg < 1e-15 || CONST_PI - 1e-15 < arg) only_real = true;
    if (only_real || arg < CONST_PI_2 - 1e-15 || CONST_PI_2 + 1e-15 < arg) real = to_string_g(value.real(), only_real ? precision : precision / 2);

    size_t index = real.find("e");
    if (index != std::string::npos) {
        if (real[index + 1] == '+') real.replace(index, 2, "*10^");
        else {
            real.replace(index, 1, "*10^(");
            real += ")";
        }
    }
    if (only_real) return real;
    if (value.imag() == 1.0) {
        if (real.empty()) return "i";
        return real + "+i";
    }
    if (value.imag() == -1.0) return real + "-i";

    std::string imag = to_string_g(value.imag(), precision / 2);
    index = imag.find("e");
    if (index == std::string::npos){
        imag += "i";
    }
    else {
        if (imag[index + 1] == '+') imag.replace(index, 2, "*10^");
        else {
            imag.replace(index, 1, "*10^(");
            imag += ")";
        }
        imag.insert(index, "i");
    }
    if (use_break && !real.empty() && real.length() + imag.length() > precision) real += "\n";
    if (value.imag() > 0) return real + "+" + imag;
    return real + imag;
}

}
