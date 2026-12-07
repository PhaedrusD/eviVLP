#include <iostream>       // Input-output stream library
#include <fstream>        // File stream library
#include <sstream>        // String stream library
#include <string>         // String library
#include <map>
#include <set>
#include <vector>         // Vector library
#include <cmath>          // Math functions library
#include <algorithm>      // Algorithm library
#include <iterator>       // Iterator library

using namespace std;    // Standard namespace for C++ libraries

const int SIZE = 1000;   // Maximum size for arrays

// Struct to represent an atom
struct Atom {
    string type;         // Atom type
    double coords[3];    // Atom coordinates
};

// Struct to store topology information of a residue
struct ResidueInfo {
    string line;         // Line containing residue information
};

// Function to read topology information from a file
vector<ResidueInfo> readTopologyInfo(const string& filename) {
    vector<ResidueInfo> topologyInfo;   // Vector to store topology information
    ifstream file(filename.c_str());    // Open file stream

    string line;    // String to store each line of the file
    bool readTopology = false;  // Flag to indicate whether topology information is being read

    // Read lines from the file until the end is reached
    while (getline(file, line)) {
        // Check if "RESI" is found to start reading topology information
        if (line.find("RESI") != string::npos) {
            readTopology = true;
        }
        // Check if "END" is found to stop reading topology information
        if (readTopology && line.find("END") != string::npos) {
            break;
        }
        // Store topology information lines in the vector
        if (readTopology) {
            topologyInfo.push_back({line});
        }
    }

    file.close();  // Close the file
    return topologyInfo;  // Return the vector containing topology information
}

// Function to read atom data from a PDB file
int readData(const string& filename, Atom atoms[SIZE]) {
    ifstream inFile(filename);   // Open file stream
    string line;    // String to store each line of the file
    int numatoms = 0;   // Counter for the number of atoms read

    // Read lines from the file until the end is reached
    while (getline(inFile, line)) {
        // Check if the line represents an atom ("HETATM" prefix)
        if (line.substr(0,6) == "HETATM" || line.substr(0, 4) == "ATOM") {
            // Parse atom type and coordinates from the line
            string atomType = line.substr(12, 4);
            double x, y, z;
            istringstream iss(line.substr(30));
            iss >> x >> y >> z;

            // Store atom data in the Atom array
            atoms[numatoms].type = atomType;
            atoms[numatoms].coords[0] = x;
            atoms[numatoms].coords[1] = y;
            atoms[numatoms].coords[2] = z;

            numatoms++;  // Increment the atom counter

            // Check if maximum number of atoms is reached
            if (numatoms >= SIZE) {
                cerr << "Maximum number of atoms reached." << endl;
                break;
            }
        } 
    }
    inFile.close();  // Close the file
    return numatoms;  // Return the number of atoms read
}

// Function to calculate distance between two atoms
double Distance(const Atom& atom1, const Atom& atom2) {
    // Calculate the differences in coordinates
    double dx = atom2.coords[0] - atom1.coords[0];
    double dy = atom2.coords[1] - atom1.coords[1];
    double dz = atom2.coords[2] - atom1.coords[2];
    // Calculate and return the Euclidean distance
    return sqrt(dx * dx + dy * dy + dz * dz);
}

// Function to calculate angle formed by three atoms
double Angle(const Atom& atom1, const Atom& atom2, const Atom& atom3) {
    // Calculate the vectors between atoms
    double vec1[3] = {atom1.coords[0] - atom2.coords[0],atom1.coords[1] - atom2.coords[1], atom1.coords[2] - atom2.coords[2]};
    double vec2[3] = {atom3.coords[0] - atom2.coords[0],atom3.coords[1] - atom2.coords[1], atom3.coords[2] - atom2.coords[2]};
    
    // Calculate dot product and magnitudes of vectors
    double dotProduct = vec1[0] * vec2[0] + vec1[1] * vec2[1] + vec1[2] * vec2[2];
    double magnitude1 = sqrt(vec1[0] * vec1[0] + vec1[1] * vec1[1] + vec1[2] * vec1[2]);
    double magnitude2 = sqrt(vec2[0] * vec2[0] + vec2[1] * vec2[1] + vec2[2] * vec2[2]);
    
    // Calculate the angle in radians and convert to degrees
    double angleRad = acos(dotProduct / (magnitude1 * magnitude2));
    double angleDeg = angleRad * 180.0 / M_PI;

    return angleDeg;  // Return the angle in degrees
}

#include <cmath> // Include the cmath library for trigonometric functions

// Function to calculate dihedral angle formed by four atoms
double dihedral(const Atom& atom1, const Atom& atom2, const Atom& atom3, const Atom& atom4) {
    // Calculate vectors between atoms
    double vec1[3] = {atom1.coords[0] - atom2.coords[0], atom1.coords[1] - atom2.coords[1], atom1.coords[2] - atom2.coords[2]};
    double vec2[3] = {atom3.coords[0] - atom2.coords[0], atom3.coords[1] - atom2.coords[1], atom3.coords[2] - atom2.coords[2]};
    double vec3[3] = {atom2.coords[0] - atom3.coords[0], atom2.coords[1] - atom3.coords[1], atom2.coords[2] - atom3.coords[2]};
    double vec4[3] = {atom4.coords[0] - atom3.coords[0], atom4.coords[1] - atom3.coords[1], atom4.coords[2] - atom3.coords[2]};
   
    // Calculate normals to the planes defined by vectors
    double normal1[3] = {
        vec1[1] * vec2[2] - vec1[2] * vec2[1],
        vec1[2] * vec2[0] - vec1[0] * vec2[2],
        vec1[0] * vec2[1] - vec1[1] * vec2[0]
    };
    double normal2[3] = {
        vec3[1] * vec4[2] - vec3[2] * vec4[1],
        vec3[2] * vec4[0] - vec3[0] * vec4[2],
        vec3[0] * vec4[1] - vec3[1] * vec4[0]
    };

    // Calculate dot product and magnitudes of normals
    double ndotProduct = normal1[0] * normal2[0] + normal1[1] * normal2[1] + normal1[2] * normal2[2];
    double nmagnitude1 = sqrt(normal1[0] * normal1[0] + normal1[1] * normal1[1] + normal1[2] * normal1[2]);
    double nmagnitude2 = sqrt(normal2[0] * normal2[0] + normal2[1] * normal2[1] + normal2[2] * normal2[2]);

    // Calculate cross product of normal vectors
    double crossProduct[3] = {
        normal1[1] * normal2[2] - normal1[2] * normal2[1],
        normal1[2] * normal2[0] - normal1[0] * normal2[2],
        normal1[0] * normal2[1] - normal1[1] * normal2[0]
    };

    // Calculate the magnitude of the cross product
    double crossMagnitude = sqrt(crossProduct[0] * crossProduct[0] + crossProduct[1] * crossProduct[1] + crossProduct[2] * crossProduct[2]);

    // Check for division by zero
    if (nmagnitude1 == 0 || nmagnitude2 == 0 || crossMagnitude == 0) {
        return 0.0;  // Return 0 if division by zero occurs
    }

    // Calculate the cosine of the angle
    double cosAngle = ndotProduct / (nmagnitude1 * nmagnitude2);

    // Calculate the angle in radians using asin to ensure correct sign
    double phiRad = acos(cosAngle);

    // Determine the sign of phi based on the sign of signDot
    double signDot = normal1[0] * vec4[0] + normal1[1] * vec4[1] + normal1[2] * vec4[2];
    double phiDeg;
    if (signDot <= 0) {
        phiDeg = phiRad * 180.0 / M_PI;
    } else {
        phiDeg = -phiRad * 180.0 / M_PI;
    }

    return phiDeg;  // Return the dihedral angle in degrees
}



// Function to write internal coordinate table to an output stream
// readData keeps the raw 4-character PDB name field, so atoms[].type carries
// padding (" N  ", "HB2 "). Trim only for name lookups; the IC output keeps the
// padded form so the table stays column-aligned.
static string trimName(const string& s) {
    size_t a = s.find_first_not_of(" \t");
    if (a == string::npos) return "";
    size_t b = s.find_last_not_of(" \t");
    return s.substr(a, b - a + 1);
}

// Name of the backbone amide hydrogen in this residue. The lysine reference
// residue calls it H; the cysteine and tyrosine reference residues call it HN.
// The backbone IC line and the backbone improper must use the name that is
// actually present, or psfgen silently drops them.
static string amideHydrogenName(const Atom atoms[], int numAtoms) {
    for (int i = 0; i < numAtoms; ++i)
        if (trimName(atoms[i].type) == "HN") return "HN";
    return "H";
}

// Build an adjacency list from the RESI block's BOND/DOUBLE/TRIPLE lines.
// An internal coordinate is only well conditioned when its four atoms form a
// genuine bonded path A-B-C-D. The previous version accepted any quadruple
// whose consecutive distances were under 2.1 A, which also admits pairs that
// are close but NOT bonded - two hydrogens on one carbon sit 1.79 A apart, a
// geminal H...C about 2.08 A - producing frames with ~36 degree angles and an
// H-H "bond length". psfgen then reports "bad angle" and falls back to a poor
// guess for that atom.
static vector<vector<int> > buildAdjacency(const vector<ResidueInfo>& topologyInfo,
                                           const Atom atoms[], int numAtoms) {
    // atom name -> index
    map<string, int> index;
    for (int i = 0; i < numAtoms; ++i) index[trimName(atoms[i].type)] = i;

    vector<vector<int> > adj(numAtoms);
    int bonds = 0, unmatched = 0;

    for (size_t n = 0; n < topologyInfo.size(); ++n) {
        string line = topologyInfo[n].line;
        size_t bang = line.find('!');
        if (bang != string::npos) line = line.substr(0, bang);   // drop the comment

        istringstream ss(line);
        string keyword;
        if (!(ss >> keyword)) continue;
        if (keyword != "BOND" && keyword != "DOUBLE" && keyword != "TRIPLE") continue;

        // CHARMM allows several pairs on one line
        vector<string> names;
        string tok;
        while (ss >> tok) names.push_back(tok);
        for (size_t p = 0; p + 1 < names.size(); p += 2) {
            const string& a = names[p];
            const string& b = names[p + 1];
            // atoms of the neighbouring residue (-C, +N) are not in this list
            if (index.find(a) == index.end() || index.find(b) == index.end()) {
                if (a[0] != '-' && a[0] != '+' && b[0] != '-' && b[0] != '+') ++unmatched;
                continue;
            }
            int ia = index[a], ib = index[b];
            adj[ia].push_back(ib);
            adj[ib].push_back(ia);
            ++bonds;
        }
    }
    std::cout << "Adjacency: " << bonds << " intra-residue bonds";
    if (unmatched) std::cout << " (" << unmatched << " BOND entries named atoms not in the PDB)";
    std::cout << std::endl;
    return adj;
}

// An angle is "bent" when it is far enough from 0 and 180 degrees for a
// dihedral that uses it to be well defined.
static bool bentAngle(double a) {
    return !std::isnan(a) && a >= 5.0 && a <= 175.0;
}

// Nearest atom, through bonds on b's side (never through c or d), that lies
// off the b-c axis. Returns -1 if every atom on that side is on the axis.
static int offAxisAtom(const Atom atoms[], const vector<vector<int> >& adj,
                       int b, int c, int d) {
    vector<int> queue(1, b);
    vector<char> seen(adj.size(), 0);
    seen[b] = seen[c] = seen[d] = 1;
    for (size_t q = 0; q < queue.size(); ++q) {
        int u = queue[q];
        for (size_t n = 0; n < adj[u].size(); ++n) {
            int v = adj[u][n];
            if (seen[v]) continue;
            seen[v] = 1;
            if (bentAngle(Angle(atoms[v], atoms[b], atoms[c]))) return v;
            queue.push_back(v);   // on the axis: keep walking along the chain
        }
    }
    return -1;
}

void writeInternalCoordinateTable(const Atom atoms[], int numAtoms, std::ostream& out,
                                  const vector<vector<int> >& adj) {
    // Walk genuine bonded paths A-B-C-D rather than every quadruple of atoms.
    // Both directions of each path are emitted, so guesscoord can place either
    // terminal atom. This is also far cheaper: O(N * degree^3) instead of O(N^4).
    long emitted = 0;
    for (int i = 0; i < numAtoms; ++i) {
        for (size_t jj = 0; jj < adj[i].size(); ++jj) {
            int j = adj[i][jj];
            for (size_t kk = 0; kk < adj[j].size(); ++kk) {
                int k = adj[j][kk];
                if (k == i) continue;
                for (size_t ll = 0; ll < adj[k].size(); ++ll) {
                    int l = adj[k][ll];
                    if (l == i || l == j) continue;   // no repeated atom in a frame

                    double distAB = Distance(atoms[i], atoms[j]);
                    double distBC = Distance(atoms[j], atoms[k]);
                    double distCD = Distance(atoms[k], atoms[l]);
                    double angleABC = Angle(atoms[i], atoms[j], atoms[k]);
                    double angleBCD = Angle(atoms[j], atoms[k], atoms[l]);
                    double dihedralABCD = dihedral(atoms[i], atoms[j], atoms[k], atoms[l]);

                    if (distAB * distBC * distCD == 0) continue;
                    if (std::isnan(angleABC) || std::isnan(angleBCD) || std::isnan(dihedralABCD)) continue;
                    // a near-collinear A-B-C or B-C-D leaves the dihedral undefined
                    if (angleABC < 5.0 || angleABC > 175.0) continue;
                    if (angleBCD < 5.0 || angleBCD > 175.0) continue;

                    out << "IC " << atoms[i].type << " " << atoms[j].type << " "
                        << atoms[k].type << " " << atoms[l].type << "  "
                        << distAB << " " << angleABC << "  " << dihedralABCD << " "
                        << angleBCD << "  " << distCD << std::endl;
                    ++emitted;
                }
            }
        }
    }
    std::cout << "IC table: " << emitted << " bonded-path entries" << std::endl;

    // ---- linear groups (alkyne, nitrile, azide, allene) -------------------
    // The loop above skips every bonded path that contains a ~180 degree
    // angle, so an atom inside a linear group, or the first atom beyond one,
    // could be left with no entry at all and psfgen would have to improvise
    // its position.
    //
    // psfgen places atom D of "IC A B C D" at distance CD from C, at angle
    // B-C-D, rotated by the dihedral about the B->C axis in the frame that
    // A, B and C define. Two facts make linear groups tractable:
    //   * if B-C-D is linear, D lies on the B->C axis and the dihedral drops
    //     out, so D is placed exactly whatever the dihedral says;
    //   * A only has to lie off the B-C axis; it need not be bonded to B.
    // So for each (B, C, D) the loop above could not serve, take the nearest
    // off-axis atom on B's side as A.
    //
    // An entry whose B-C-D is linear cannot be run backwards: that would
    // place A from three collinear atoms. Its A-B distance is written as
    // 0.0000, which psfgen reads as "unknown" and uses only as a last resort.
    long linear = 0;
    for (int k = 0; k < numAtoms; ++k) {                 // C
        for (size_t ll = 0; ll < adj[k].size(); ++ll) {
            int l = adj[k][ll];                          // D, bonded to C
            for (size_t jj = 0; jj < adj[k].size(); ++jj) {
                int j = adj[k][jj];                      // B, bonded to C
                if (j == l) continue;

                double angleBCD = Angle(atoms[j], atoms[k], atoms[l]);
                if (std::isnan(angleBCD) || angleBCD < 5.0) continue;
                bool bcdBent = bentAngle(angleBCD);

                // already written by the bonded-path loop?
                bool covered = false;
                if (bcdBent) {
                    for (size_t ii = 0; ii < adj[j].size() && !covered; ++ii) {
                        int i = adj[j][ii];
                        if (i == k || i == l) continue;
                        if (bentAngle(Angle(atoms[i], atoms[j], atoms[k])) &&
                            !std::isnan(dihedral(atoms[i], atoms[j], atoms[k], atoms[l])))
                            covered = true;
                    }
                }
                if (covered) continue;

                int i = offAxisAtom(atoms, adj, j, k, l);   // A
                if (i < 0) continue;

                double distAB = Distance(atoms[i], atoms[j]);
                double distCD = Distance(atoms[k], atoms[l]);
                double angleABC = Angle(atoms[i], atoms[j], atoms[k]);
                double dihedralABCD = dihedral(atoms[i], atoms[j], atoms[k], atoms[l]);
                if (distAB == 0 || distCD == 0) continue;
                if (std::isnan(dihedralABCD)) {
                    if (bcdBent) continue;       // cannot orient D without it
                    dihedralABCD = 0.0;          // D is on the axis: irrelevant
                }

                out << "IC " << atoms[i].type << " " << atoms[j].type << " "
                    << atoms[k].type << " " << atoms[l].type << "  ";
                if (bcdBent) out << distAB; else out << "0.0000";
                out << " " << angleABC << "  " << dihedralABCD << " "
                    << angleBCD << "  " << distCD << std::endl;
                ++linear;
            }
        }
    }
    if (linear)
        std::cout << "IC table: " << linear << " entries for linear groups" << std::endl;

    // Add an additional line at the end
    const string amideH = amideHydrogenName(atoms, numAtoms);
    out << "IC -C   CA   *N   " << amideH << string(6 - amideH.size(), ' ')
        << "1.3482 123.5700  180.0000 115.1100  0.9988" << std::endl;
    out << "IC -C   N    CA   C     1.3482 123.5700  180.0000 107.2900  1.5187" << std::endl;
    out << "IC N    CA   C    +N    1.4504 107.2900  180.0000 117.2700  1.3478" << std::endl;
    out << "IC +N   CA   *C   O     1.3478 117.2700  180.0000 120.7900  1.2277" << std::endl;
    out << "IC CA   C    +N   +CA   1.5187 117.2700  180.0000 124.9100  1.4487" << std::endl;
    out << "END" << std::endl;
}


// Function to insert topology information into a PDB file
void insertTopologyInfo(const string& pdbFilename, const vector<ResidueInfo>& topologyInfo, const Atom atoms[], int numAtoms) {
    ifstream pdbFile(pdbFilename);    // Open original PDB file for reading
    ofstream tempFile("temp.pdb");    // Create temporary file for writing

    string line;  // String to store each line of the file

    // Copy lines from original PDB file until "END" is found
    while (getline(pdbFile, line)) {
        if (line.find("END") != string::npos) {
            break;  // Stop copying when "END" is found
        }
        tempFile << line << endl;  // Write line to temporary file
    }
    // Insert topology information into the temporary file
    for (const auto& info : topologyInfo) {
        tempFile << info.line << endl;  // Write topology information line by line
    }

    // Link to the next residue, and the backbone terms every CHARMM36 amino
    // acid carries (compare RESI LYS in top_all36_prot.rtf): the two backbone
    // impropers and the phi/psi correction map (CMAP). Without these lines
    // psfgen builds the residue with no CMAP term and no backbone impropers.
    // The amide hydrogen is named H or HN, depending on the reference residue.
    tempFile << "BOND C    +N" << endl;
    tempFile << "IMPR N -C CA " << amideHydrogenName(atoms, numAtoms)
             << "  C CA +N O" << endl;
    tempFile << "CMAP -C  N  CA  C   N  CA  C  +N" << endl;

    vector<vector<int> > adj = buildAdjacency(topologyInfo, atoms, numAtoms);

    // Write the internal coordinate table to the temporary file
    writeInternalCoordinateTable(atoms, numAtoms, tempFile, adj);

    // Write the remaining lines from the original PDB file
    while (getline(pdbFile, line)) {
        tempFile << line << endl;  // Write remaining lines to temporary file
    }

    pdbFile.close();    // Close the original PDB file
    tempFile.close();    // Close the temporary file

    // Rename the temporary file to replace the original PDB file
    if (rename("temp.pdb", pdbFilename.c_str()) != 0) {
        cerr << "Error renaming temporary file." << endl;  // Display error message if renaming fails
    }
}

//Run using: g++ -std=c++11 -o IC_naa IC_table_naa.cpp
// Main function
int main() {
    std::string residueFilename = "nad.str";  // File containing topology information
    string pdbFilename = "top_all36_cgenff_CBD.rtf";  // Original PDB file name

    Atom atoms[SIZE];  // Array to store atom data

    // Read atom data from PDB file
    int numAtoms = readData("nad.pdb", atoms);
    std::cout << "Number of atoms read: " << numAtoms << std::endl;

    // Read topology information from file
    auto topologyInfo = readTopologyInfo(residueFilename);
    std::cout << "Topology information read" << std::endl;

    // Insert topology information into PDB file
    insertTopologyInfo(pdbFilename, topologyInfo, atoms, numAtoms);
    std::cout << "Topology information inserted" << std::endl;

    // Open PDB file for appending
    std::ofstream pdbFileAppend(pdbFilename, std::ios_base::app);
    if (!pdbFileAppend.is_open()) {
        cerr << "Error opening pdb file for appending." << endl;  // Display error message if file opening fails
        return 1;
        
    }
}