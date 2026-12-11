#include "tests/check.hpp"
int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("test suite is required");
        const std::string suite = argv[1];
        if (suite == "numerics") numerics();
        else if (suite == "continuity") continuity();
        else if (suite == "contract") contract();
        else if (suite == "batch") batch_suite();
        else throw std::runtime_error("unknown test suite");
        std::cout << suite << " passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
