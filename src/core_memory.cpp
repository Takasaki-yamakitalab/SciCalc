#include <algorithm>
#include <exception>
#include <fstream>
#include "../include/SciCalc/core.hpp"
#include "../include/SciCalc/matrix.hpp"
#include "../include/SciCalc/tools.hpp"

namespace sci_calc {
int SciCalc::set_memory() { return set_memory(m_path); }
int SciCalc::save_memory() { return save_memory(m_path); }
int SciCalc::set_memory(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (ifs.is_open()) {
        try {
            m_memory = loadMemories(ifs);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << std::endl;
        }
        try {
            m_original_functions = loadOriginalFunctions(ifs);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << std::endl;
        }
        try {
            m_matrix_memory = loadMatrixMemory(ifs);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << std::endl;
        }
    }
    // {
    //     std::ifstream ifs(path, std::ios::binary);
    //     if (ifs.is_open()) {
    //         try {
    //             m_memory = loadMemories(ifs);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    // {
    //     std::ifstream ifs(path + "_mat", std::ios::binary);
    //     if (ifs.is_open()) {
    //         try {
    //             m_matrix_memory = loadMatrixMemory(ifs);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    // {
    //     std::ifstream ifs(path + "_fnc", std::ios::binary);
    //     if (ifs.is_open()) {
    //         try {
    //             m_original_functions = loadOriginalFunctions(ifs);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    return 0;
}
int SciCalc::save_memory(const std::string& path) {
    if (is_debug) {
        std::vector<std::vector<std::string>> dat;
        for (auto& mem : m_memory) {
            dat.push_back({mem.name, std::to_string(mem.value.real()), std::to_string(mem.value.imag())});
        }
        write_csv("mems.csv", dat);
    }

    formatMemories(m_memory);

    if (is_debug) {
        std::vector<std::vector<std::string>> dat;
        for (auto& mem : m_memory) {
            dat.push_back({mem.name, std::to_string(mem.value.real()), std::to_string(mem.value.imag())});
        }
        write_csv("formated_mems.csv", dat);
    }

    std::ofstream ofs(path, std::ios::binary);
    if (ofs.is_open()) {
        try {
            saveMemories(ofs, m_memory);
            saveOriginalFunctions(ofs, m_original_functions);
            saveMatrixMemory(ofs, m_matrix_memory);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << std::endl;
        }
    }
    // {
    //     std::ofstream ofs(path, std::ios::binary);
    //     if (ofs.is_open()) {
    //         try {
    //             saveMemories(ofs, m_memory);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    // {
    //     std::ofstream ofs(path + "_mat", std::ios::binary);
    //     if (ofs.is_open()) {
    //         try {
    //             saveMatrixMemory(ofs, m_matrix_memory);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    // {
    //     std::ofstream ofs(path + "_fnc", std::ios::binary);
    //     if (ofs.is_open()) {
    //         try {
    //             saveOriginalFunctions(ofs, m_original_functions);
    //         } catch (const std::exception& e) {
    //             std::cerr << "[ERROR] " << e.what() << std::endl;
    //         }
    //     }
    // }
    return 0;
}
int SciCalc::reset_default_mems() {
    assign_memory("ans", 0.0);
    assign_memory("preans", 0.0);
    assign_memory("~pi", std::atan(1.0) * 4.0);
    assign_memory("e", std::exp(1.0));
    assign_memory("g", 9.80665);
    assign_memory("R", 8.31446261815324);
    assign_memory("c", 299792458);
    assign_memory("G", 6.67430e-11);
    assign_memory("h", 6.62607015e-34);
    assign_memory("i", {0, 1.0});
    assign_memory("~radian", convert_angular_unit(1.0, RADIAN, this->angular_unit));
    assign_memory("~degree", convert_angular_unit(1.0, DEGREE, this->angular_unit));
    assign_memory("~gradian", convert_angular_unit(1.0, GRADIAN, this->angular_unit));
    assign_memory_matrix("ans", get_memory("ans"));
    assign_memory_matrix("preans", get_memory("ans"));
    assign_memory_matrix("~pi", get_memory("~pi"));
    assign_memory_matrix("e", get_memory("e"));
    assign_memory_matrix("g", get_memory("g"));
    assign_memory_matrix("R", get_memory("R"));
    assign_memory_matrix("c", get_memory("c"));
    assign_memory_matrix("G", get_memory("G"));
    assign_memory_matrix("h", get_memory("h"));
    assign_memory_matrix("i", get_memory("i"));
    assign_memory_matrix("~radian", get_memory("~radian"));
    assign_memory_matrix("~degree", get_memory("~degree"));
    assign_memory_matrix("~gradian", get_memory("~gradian"));
    return 0;
}

int SciCalc::get_memory_id(const std::string& name) {
    int id = 0;
    for (id = 0; id < m_memory.size(); id++) {
        if (m_memory[id].name == name) {
            return id;
        }
    }
    // if the name is new, create a new one
    m_memory.emplace_back(name, 0.0);
    return id;
}
Complex SciCalc::get_memory(const std::string& name) { return m_memory[get_memory_id(name)].value; }
Complex SciCalc::assign_memory(const std::string& name, Complex val) {
    m_memory[get_memory_id(name)].value = val;
    return val;
}

CMatrix SciCalc::get_memory_matrix(const std::string& name) {
    int id = get_memory_id(name);
    if (m_matrix_memory.count(id) == 0) {
        m_matrix_memory[id] = CMatrix(m_memory[id].value);
    }
    return m_matrix_memory[id];
}
CMatrix SciCalc::assign_memory_matrix(const std::string& name, const CMatrix& mat) {
    size_t prev_size = m_memory.size();
    int id = get_memory_id(name);
    m_matrix_memory[id] = mat;
    if (m_memory.size() != prev_size && mat.is_scalar()) m_memory[id].value = mat(0, 0);
    return mat;
}

std::vector<Memory> SciCalc::get_all_memories() { return this->m_memory; }
void SciCalc::load_memories(const std::vector<Memory>& mems) { this->m_memory = mems; }

std::unordered_map<int, CMatrix> SciCalc::get_all_matrix_memories() { return this->m_matrix_memory; }
void SciCalc::load_matrix_memories(const std::unordered_map<int, CMatrix>& mems) { this->m_matrix_memory = mems; }

int SciCalc::list_var_id(int id) {
    for (int i : this->m_var_id_stack) {
        if (i == id) return 0;
    }
    this->m_var_id_stack.push_back(id);

    auto sort_var_id = [&](int& a, int& b) -> bool { return m_memory[a].name < m_memory[b].name; };
    std::sort(m_var_id_stack.begin(), m_var_id_stack.end(), sort_var_id);

    return 1;
}
}  // namespace sci_calc
