#ifndef FILEREADER_H
#define FILEREADER_H

#include <string>
#include "ParticleContainer.h"

class FileReader {
public:
    FileReader() = default;
    ~FileReader() = default;

    void readFile(ParticleContainer& container, const char* filename);
};

#endif // FILEREADER_H