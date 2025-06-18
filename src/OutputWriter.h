// OutputWriter.h
#ifndef OUTPUTWRITER_H
#define OUTPUTWRITER_H


#include "ParticleContainer.h"

class OutputWriter {
public:
    virtual void writeOutput(ParticleContainer& container, int iteration) = 0;
    virtual ~OutputWriter() = default;
};

#endif // OUTPUTWRITER_H