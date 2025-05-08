/*
 * FileReader.cpp
 *
 *  Created on: 23.02.2010
 *      Author: eckhardw
 */

#include "FileReader.h"
#include <fstream>
#include <iostream>
#include <sstream>

void FileReader::readFile(ParticleContainer& container, const char* filename) {
    std::array<double, 3> x;
    std::array<double, 3> v;
    double m;
    int num_particles = 0;

    std::ifstream input_file(filename);
    std::string tmp_string;

    if (input_file.is_open()) {
        getline(input_file, tmp_string);

        while (tmp_string.empty() || tmp_string[0] == '#') {
            getline(input_file, tmp_string);
        }

        std::istringstream numstream(tmp_string);
        numstream >> num_particles;

        getline(input_file, tmp_string);

        for (int i = 0; i < num_particles; i++) {
            std::istringstream datastream(tmp_string);

            for (auto& xj : x) datastream >> xj;
            for (auto& vj : v) datastream >> vj;
            datastream >> m;

            container.emplaceParticle(x, v, m, 0);  // Typ 0 als Standardwert

            getline(input_file, tmp_string);
        }
    } else {
        std::cerr << "Error: could not open file " << filename << std::endl;
        exit(-1);
    }
}
