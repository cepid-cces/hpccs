/*
 * This program is licensed granted by STATE UNIVERSITY OF CAMPINAS – UNICAMP (the “University”)
 * for use of HIGH PERFORMANCE COLLISION CROSS SECTION - HPCCS (“the Software”) through this website
 * https://github.com/cepid-cces/hpccs (the ”Website”).
 *
 * By downloading the Software through the Website, you (the “Licensee”) are confirming that you agree
 * that your use of the Software is subject to the academic license terms.
 *
 * For more information about HPCCS please contact: skaf@iqm.unicamp.br (Munir Skaf)
 * or leandro.zanotto@gmail.com (Leandro Zanotto).
 *
 */

/*
 * Input files: config/config.in, the L-J parameter table and the PQR file (see src/fhandler.cpp,
 * items 1.5, 1.6 and 1.7).
 */

#include <headers/molecule.hpp>
#include <sys/stat.h>
#include <unistd.h>

#ifndef SRC_HEADERS_FHANDLER_HPP_
#define SRC_HEADERS_FHANDLER_HPP_

int fcoordinates(const char *filename);

// Reads and validates config/config.in (item 1.7); false on error (message printed)
bool readConfig(const char *path, int &numberOfConformations);

#endif /* SRC_HEADERS_FHANDLER_HPP_ */
