//
// Created by niko on 22.05.2025.
//
#include "gtest/gtest.h"
#include "CuboidFileReader.h"
#include "ParticleContainer.h"
#include "DirectSumContainer.h"

#include <fstream>
#include <string>
#include <cstdio>  // for remove()


/**
 * @brief Helper to write a test file.
 */
void writeTestFile(const std::string& filename, const std::string& content) {
    std::ofstream file(filename);
    file << content;
    file.close();
}

/**
 * @test ValidFileCreatesParticles
 * @brief Tests that valid input creates the expected number of particles.
 */
TEST(CuboidFileReaderTest, ValidFileCreatesParticles) {
    const std::string filename = "test_valid_cuboid.txt";
    writeTestFile(filename,
                  "# test cuboid\n"
                  "0 0 0 2 2 1 1.0 1.0 0 0 0 0.1\n"
    );

    DirectSumContainer container;
    CuboidFileReader::readCuboidsFromFile(container, filename);

    // 2×2×1 = 4 particles
    EXPECT_EQ(container.getParticles().size(), 4);

    std::remove(filename.c_str());
}

/**
 * @test ThrowsOnInvalidFormat
 * @brief Tests that a line with missing values throws an exception.
 */
TEST(CuboidFileReaderTest, ThrowsOnInvalidFormat) {
    const std::string filename = "test_invalid_format.txt";
    writeTestFile(filename,
                  "0 0 0 2 2 1 1.0 1.0 0 0\n"  // missing vz and thermalVel
    );

    DirectSumContainer container;
    CuboidFileReader reader;

    EXPECT_THROW(reader.readCuboidsFromFile(container, filename), std::runtime_error);
    std::remove(filename.c_str());
}

/**
 * @test ThrowsOnInvalidDimensions
 * @brief Tests that non-positive dimensions throw an exception.
 */
TEST(CuboidFileReaderTest, ThrowsOnInvalidDimensions) {
    const std::string filename = "test_invalid_dims.txt";
    writeTestFile(filename,
                  "0 0 0 0 2 1 1.0 1.0 0 0 0 0.1\n"  // N1 = 0 → invalid
    );

    DirectSumContainer container;
    CuboidFileReader reader;

    EXPECT_THROW(reader.readCuboidsFromFile(container, filename), std::runtime_error);
    std::remove(filename.c_str());
}

/**
 * @test SkipsCommentsAndEmptyLines
 * @brief Tests that comments and blank lines are skipped.
 */
TEST(CuboidFileReaderTest, SkipsCommentsAndEmptyLines) {
    const std::string filename = "test_comments.txt";
    writeTestFile(filename,
                  "# This is a comment\n"
                  "\n"
                  "0 0 0 1 1 1 1.0 1.0 0 0 0 0.1\n"
    );

    DirectSumContainer container;
    CuboidFileReader::readCuboidsFromFile(container, filename);

    EXPECT_EQ(container.getParticles().size(), 1);
    std::remove(filename.c_str());
}
