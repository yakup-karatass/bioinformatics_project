// Usage: build_index <GRCh38.fa> <out_dir>
#include <iostream>
#include "crispr/engine.hpp"

int main(int argc, char ** argv)
{
    if (argc != 3)
    {
        std::cerr << "usage: build_index <genome.fa> <out_dir>\n";
        return 2;
    }
    try
    {
        crispr::Engine::build(argv[1], argv[2]);
        std::cout << "index written to " << argv[2] << '\n';
    }
    catch (std::exception const & e)
    {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
}
