#include "packet.hpp"

#include <iostream>

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: validate_packet PACKET\n";
        return 2;
    }
    try {
        const Packet packet = load_packet(argv[1]);
        std::cout << "VALID " << packet.rows << " " << packet.columns
                  << " " << packet.entries << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "REJECT " << error.what() << "\n";
        return 1;
    }
}
