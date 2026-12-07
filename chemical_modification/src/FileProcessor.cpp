// FileProcessor.cpp
#include "FileProcessor.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cctype>

FileProcessor::FileProcessor(const std::string& templateFilePath)
    : templateFilePath(templateFilePath) {}

bool FileProcessor::ProcessAminoAcidFile(const std::string& aminoAcid, 
                                        const std::string& firstBondedAtom, 
                                        const std::string& thirdBondedAtom) {
    // Get the correct filename based on amino acid selection
    std::string fileName = GetAminoAcidFileName(aminoAcid, false);
    
    if (fileName.empty()) {
        std::cerr << "Invalid amino acid selection: " << aminoAcid << "\n";
        return false;
    }
    
    std::cout << "Processing file: " << fileName << "\n";
    std::cout << "First bonded atom: " << firstBondedAtom << "\n";
    std::cout << "Third bonded atom: " << thirdBondedAtom << "\n";
    
    // Replace *T1 with first bonded atom
    if (!firstBondedAtom.empty()) {
        if (!ReplaceInFile(fileName, "*T1", firstBondedAtom)) {
            std::cerr << "Failed to replace TEST_ATOM1 in " << fileName << "\n";
            return false;
        }
    }
    
    // Replace *T3 with third bonded atom
   if (!thirdBondedAtom.empty()) {
        if (!ReplaceInFile(fileName, "*T3", thirdBondedAtom)) {
            std::cerr << "Failed to replace TEST_ATOM3 in " << fileName << "\n";
            return false;
        }
    }
    
    std::cout << "Successfully processed " << fileName << "\n";
    return true;
}

void FileProcessor::ResetAminoAcidFile(const std::string& aminoAcid) {
    std::string templateFileName = GetAminoAcidFileName(aminoAcid, true);
    std::string targetFileName = GetAminoAcidFileName(aminoAcid, false);
    
    if (templateFileName.empty() || targetFileName.empty()) {
        std::cerr << "Invalid amino acid selection for reset: " << aminoAcid << "\n";
        return;
    }
    
    std::ifstream templateFile(templateFileName);
    if (!templateFile.is_open()) {
        std::cerr << "Failed to open template file: " << templateFileName << "\n";
        return;
    }
    
    std::ofstream targetFile(targetFileName);
    if (!targetFile.is_open()) {
        std::cerr << "Failed to open target file: " << targetFileName << "\n";
        return;
    }
    
    targetFile << templateFile.rdbuf();
    std::cout << "Reset " << targetFileName << " from " << templateFileName << "\n";
}

bool FileProcessor::ProcessPatchMakerFile(const std::string& aminoAcid,
                                         const std::vector<std::string>& bondedAtoms,
                                         const std::vector<std::string>& deletedAtoms) {
    std::string fileName     = GetPatchMakerFileName(aminoAcid, false);
    std::string templateName = GetPatchMakerFileName(aminoAcid, true);
    
    if (fileName.empty()) {
        std::cerr << "Invalid amino acid selection: " << aminoAcid << "\n";
        return false;
    }
    
    std::cout << "Processing patch_maker file: " << fileName << " from " << templateName << "\n";
    
    // Create atom_name array (bonded + deleted atoms)
    std::vector<std::string> atomNameArray = CreateAtomNameArray(bondedAtoms, deletedAtoms);
    
    // Create atom_info array (bonded atoms only)
    std::vector<std::string> atomInfoArray = CreateAtomInfoArray(bondedAtoms);
    
    // Always fill from the template. The working copy (patch_maker_<aa>.py) is
    // a per-run output and does not exist on a fresh install; reading it here
    // was why Process Patch Maker failed with "failed to open patch_maker_lys.py"
    // on a clean checkout. ResetPatchMakerFile afterwards is now just tidy-up.
    std::ifstream file(templateName);
    if (!file.is_open()) {
        std::cerr << "Failed to open " << templateName << "\n";
        return false;
    }
    
    std::ostringstream buffer;
    buffer << file.rdbuf();
    std::string fileContent = buffer.str();
    file.close();
    
    // Replace atom_name array
    std::ostringstream atomNameStr;
    atomNameStr << "atom_name = [";
    for (size_t i = 0; i < atomNameArray.size(); ++i) {
        atomNameStr << "'" << atomNameArray[i] << "'";
        if (i < atomNameArray.size() - 1) {
            atomNameStr << ", ";
        }
    }
    atomNameStr << "]";
    
    // Replace atom_info array
    std::ostringstream atomInfoStr;
    atomInfoStr << "atom_info = [";
    for (size_t i = 0; i < atomInfoArray.size(); ++i) {
        atomInfoStr << "'" << atomInfoArray[i] << "'";
        if (i < atomInfoArray.size() - 1) {
            atomInfoStr << ", ";
        }
    }
    atomInfoStr << "]";
    
    // Find and replace the atom_name line
    size_t atomNamePos = fileContent.find("atom_name = [");
    if (atomNamePos != std::string::npos) {
        size_t endPos = fileContent.find("]", atomNamePos);
        if (endPos != std::string::npos) {
            fileContent.replace(atomNamePos, endPos - atomNamePos + 1, atomNameStr.str());
            std::cout << "Replaced atom_name array\n";
        }
    }
    
    // Find and replace the atom_info line
    size_t atomInfoPos = fileContent.find("atom_info = [");
    if (atomInfoPos != std::string::npos) {
        size_t endPos = fileContent.find("]", atomInfoPos);
        if (endPos != std::string::npos) {
            fileContent.replace(atomInfoPos, endPos - atomInfoPos + 1, atomInfoStr.str());
            std::cout << "Replaced atom_info array\n";
        }
    }
    
    // Replace individual TEST_ATOM placeholders
    // Replace *T1 with first bonded atom if available
    if (!bondedAtoms.empty() && !bondedAtoms[0].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
    while ((pos = fileContent.find("*T1", pos)) != std::string::npos) {
        fileContent.replace(pos, 3, bondedAtoms[0]); // 3 is length of "*T1"
            pos += bondedAtoms[0].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of TEST_ATOM1 with " << bondedAtoms[0] << "\n";
        }
    }
    
    // Replace TEST_ATOM2 with second bonded atom if available
    if (bondedAtoms.size() > 1 && !bondedAtoms[1].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
        while ((pos = fileContent.find("*T2", pos)) != std::string::npos) {
            fileContent.replace(pos, 3, bondedAtoms[1]); // 3 is length of "*T2"
            pos += bondedAtoms[1].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of *T2 with " << bondedAtoms[1] << "\n";
        }
    }
    
    // Replace TEST_ATOM3 with third bonded atom if available
    if (bondedAtoms.size() > 2 && !bondedAtoms[2].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
        while ((pos = fileContent.find("*T3", pos)) != std::string::npos) {
            fileContent.replace(pos, 3, bondedAtoms[2]); // 3 is length of "*T3"
            pos += bondedAtoms[2].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of TEST_ATOM3 with " << bondedAtoms[2] << "\n";
        }
    }
    // Replace TEST_ATOM4 with third bonded atom if available
    if (bondedAtoms.size() > 2 && !bondedAtoms[2].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
        while ((pos = fileContent.find("*T4", pos)) != std::string::npos) {
            fileContent.replace(pos, 3, bondedAtoms[2]); // 3 is length of "*T3"
            pos += bondedAtoms[2].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of TEST_ATOM3 with " << bondedAtoms[2] << "\n";
        }
    }

    // Replace TEST_ATOM5 with third bonded atom if available
    if (bondedAtoms.size() > 2 && !bondedAtoms[2].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
        while ((pos = fileContent.find("*T5", pos)) != std::string::npos) {
            fileContent.replace(pos, 3, bondedAtoms[2]); // 3 is length of "*T3"
            pos += bondedAtoms[2].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of TEST_ATOM3 with " << bondedAtoms[2] << "\n";
        }
    }

    // Replace TEST_ATOM6 with third bonded atom if available
    if (bondedAtoms.size() > 2 && !bondedAtoms[2].empty()) {
        size_t pos = 0;
        int replacementCount = 0;
        while ((pos = fileContent.find("*T6", pos)) != std::string::npos) {
            fileContent.replace(pos, 3, bondedAtoms[2]); // 3 is length of "*T3"
            pos += bondedAtoms[2].length();
            replacementCount++;
        }
        if (replacementCount > 0) {
            std::cout << "Replaced " << replacementCount << " occurrences of TEST_ATOM3 with " << bondedAtoms[2] << "\n";
        }
    }
    // Write the updated content back to the file
    std::ofstream outFile(fileName);
    if (!outFile.is_open()) {
        std::cerr << "Failed to write to " << fileName << "\n";
        return false;
    }
    
    outFile << fileContent;
    std::cout << "Successfully processed " << fileName << "\n";
    return true;
}

void FileProcessor::ResetPatchMakerFile(const std::string& aminoAcid) {
    std::string templateFileName = GetPatchMakerFileName(aminoAcid, true);
    std::string targetFileName = GetPatchMakerFileName(aminoAcid, false);
    
    if (templateFileName.empty() || targetFileName.empty()) {
        std::cerr << "Invalid amino acid selection for patch_maker reset: " << aminoAcid << "\n";
        return;
    }
    
    std::ifstream templateFile(templateFileName);
    if (!templateFile.is_open()) {
        std::cerr << "Failed to open template file: " << templateFileName << "\n";
        return;
    }
    
    std::ofstream targetFile(targetFileName);
    if (!targetFile.is_open()) {
        std::cerr << "Failed to open target file: " << targetFileName << "\n";
        return;
    }
    
    targetFile << templateFile.rdbuf();
    std::cout << "Reset " << targetFileName << " from " << templateFileName << "\n";
}

bool FileProcessor::ReplaceInFile(const std::string& filePath, const std::string& target, const std::string& replacement) {
    std::ifstream file(filePath);
    if (!file.is_open()) {
        std::cerr << "Failed to open " << filePath << "\n";
        return false;
    }

    std::ostringstream buffer;
    buffer << file.rdbuf();
    std::string fileContent = buffer.str();
    file.close();

    // Count replacements for verification
    int replacementCount = 0;
    size_t pos = 0;
    while ((pos = fileContent.find(target, pos)) != std::string::npos) {
        fileContent.replace(pos, target.length(), replacement);
        pos += replacement.length();
        replacementCount++;
    }

    if (replacementCount == 0) {
        std::cout << "Warning: No occurrences of '" << target << "' found in " << filePath << "\n";
    } else {
        std::cout << "Replaced " << replacementCount << " occurrences of '" << target << "' with '" << replacement << "' in " << filePath << "\n";
    }

    // Write the updated content back to the file
    std::ofstream outFile(filePath);
    if (!outFile.is_open()) {
        std::cerr << "Failed to write to " << filePath << "\n";
        return false;
    }

    outFile << fileContent;
    return true;
}

std::string FileProcessor::GetAminoAcidFileName(const std::string& aminoAcid, bool isTemplate) {
    // Convert amino acid to lowercase for comparison
    std::string lowerAminoAcid = aminoAcid;
    std::transform(lowerAminoAcid.begin(), lowerAminoAcid.end(), lowerAminoAcid.begin(), ::tolower);
    
    std::string baseName;
    if (lowerAminoAcid == "lysine") {
        baseName = "orient_place_drug_lys";
    } else if (lowerAminoAcid == "cysteine") {
        baseName = "orient_place_drug_cys";
    } else if (lowerAminoAcid == "tyrosine") {
        baseName = "orient_place_drug_tyr";
    } else if (lowerAminoAcid == "n-terminus") {
        baseName = "orient_place_drug_ntrm";
    } else {
        return ""; // Invalid amino acid
    }
    
    if (isTemplate) {
        return baseName + "_template.py";
    } else {
        return baseName + ".py";
    }
}

std::string FileProcessor::GetPatchMakerFileName(const std::string& aminoAcid, bool isTemplate) {
    // Convert amino acid to lowercase for comparison
    std::string lowerAminoAcid = aminoAcid;
    std::transform(lowerAminoAcid.begin(), lowerAminoAcid.end(), lowerAminoAcid.begin(), ::tolower);
    
    std::string baseName;
    if (lowerAminoAcid == "lysine") {
        baseName = "patch_maker_lys";
    } else if (lowerAminoAcid == "cysteine") {
        baseName = "patch_maker_cys";
    } else if (lowerAminoAcid == "tyrosine") {
        baseName = "patch_maker_tyr";
    } else if (lowerAminoAcid == "n-terminus") {
        baseName = "patch_maker_ntrm";
    } else {
        return ""; // Invalid amino acid
    }
    
    if (isTemplate) {
        return baseName + "_template.py";
    } else {
        return baseName + ".py";
    }
}

std::vector<std::string> FileProcessor::CreateAtomNameArray(
    const std::vector<std::string>& bondedAtoms,
    const std::vector<std::string>& deletedAtoms) 
{
    std::vector<std::string> atomNameArray;
    
    // First add all bonded atoms (these will be replaced later)
    for (const auto& atom : bondedAtoms) {
        if (!atom.empty()) {
            atomNameArray.push_back("2" + atom);
        }
    }
    
    // Then add all deleted atoms 
    for (const auto& atom : deletedAtoms) {
        if (!atom.empty()) {
            atomNameArray.push_back("2" + atom);
        }
    }
    
    // NO PADDING - return only the real atoms
    return atomNameArray;
}

std::vector<std::string> FileProcessor::CreateAtomInfoArray(
    const std::vector<std::string>& bondedAtoms) 
{
    std::vector<std::string> atomInfoArray;
    
    // Add exactly the bonded atoms (will be replaced later)
    for (const auto& atom : bondedAtoms) {
        if (!atom.empty()) {
            atomInfoArray.push_back("2" + atom);
        }
    }
    
    // Pad to exactly 3 elements if needed
    while (atomInfoArray.size() < 3) {
        atomInfoArray.push_back(""); // Empty string as placeholder
    }
    
    return atomInfoArray;
}

std::string FileProcessor::GetAminoAcidAbbrev(const std::string& aminoAcid) {
    std::string lower = aminoAcid;
    std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
    
    if (lower == "lysine")   return "lys";
    if (lower == "cysteine") return "cys";
    if (lower == "tyrosine") return "tyr";
    return "";
}


// TMV coat-protein templates, named for the residues they mark as NAA.
// Keeping the descriptive names (rather than tmv_<abbrev>.pdb) documents which
// sites each file modifies; the GUI resolves the name from the selection.
std::string FileProcessor::GetTmvCoatProtein(const std::string& abbrev) {
    if (abbrev == "tyr") return "tmv_Y139.pdb";   // Tyr139 (nTMV, diazonium + CuAAC)
    // Lysine: the NATIVE sites Lys53 and Lys68 of wild-type TMV (the doxorubicin
    // sites of Finbloom et al. 2016). Both are marked NAA, so a run conjugates
    // at both. They keep their crystallographic CG/CD/CE/NZ, so guesscoord
    // builds only the drug - the side-chain conformation is observed, not
    // modelled - and residue 158 stays THR, so CTER is applied to an ordinary
    // residue.
    //
    // Case study 1 (kTMV, the T158K single-point mutant of Lumata et al.
    // JMCB 2024, EDC coupling to the K158 primary amine) is deliberately NOT
    // the default: it is one specific published construct, it requires a
    // mutation, residue 158 is the C-terminus so CTER lands on the NAA itself,
    // and the whole lysine side chain has to be guessed. To reproduce it, put
    // case_studies/case_study1_TMV_TEMPO/inputs/tmv_K158.pdb beside the GUI and
    // return that filename here instead.
    if (abbrev == "lys") return "tmv_K53_K68.pdb";
    return "";                                        // no TMV template for this residue
}

bool FileProcessor::ProcessPgnFile(const std::string& aminoAcid) {
    std::string abbrev = GetAminoAcidAbbrev(aminoAcid);
    if (abbrev.empty()) {
        std::cerr << "Invalid amino acid for PGN processing: " << aminoAcid << "\n";
        return false;
    }

    // N-terminus (NPC) residue was built in this run if ntrm_clean.str exists.
    // Residue 1 of the coat protein is then mutated to NPC and the default
    // NTER patch suppressed; otherwise the slot is left empty.
    // Only a lysine job builds that residue. A ntrm_clean.str left in the run
    // folder by an earlier lysine job must not put NPC into a cysteine or
    // tyrosine build.
    std::string ntermSlot;
    if (abbrev == "lys") {
        std::ifstream probe("ntrm_clean.str");
        if (probe.is_open()) ntermSlot = "; first NONE; mutate 1 NPC";
    }
    std::cout << "N-terminus slot: '" << ntermSlot << "'\n";

    for (const char* x : {"a", "b", "c"}) {
        std::string templateName = std::string("fix_") + x + "_template.pgn";
        std::string targetName   = std::string("fix_") + x + ".pgn";

        std::ifstream templateFile(templateName);
        if (!templateFile.is_open()) {
            std::cerr << "Failed to open " << templateName << "\n";
            return false;
        }
        std::ostringstream buffer;
        buffer << templateFile.rdbuf();
        std::string content = buffer.str();
        templateFile.close();

        auto replaceAll = [&content](const std::string& from, const std::string& to) {
            size_t pos = 0; int count = 0;
            while ((pos = content.find(from, pos)) != std::string::npos) {
                content.replace(pos, from.length(), to);
                pos += to.length(); count++;
            }
            return count;
        };
        int n1 = replaceAll("{{AMINO_ACID}}", abbrev);
        int n2 = replaceAll("{{NTERM}}", ntermSlot);
        std::cout << targetName << ": replaced " << n1 << " {{AMINO_ACID}}, " << n2 << " {{NTERM}}\n";

        std::ofstream outFile(targetName);
        if (!outFile.is_open()) {
            std::cerr << "Failed to write " << targetName << "\n";
            return false;
        }
        outFile << content;
    }

    // --- TMV monomer script (same slots, one coat-protein file) ---
    {
        std::string coat = GetTmvCoatProtein(abbrev);
        std::ifstream tmvTemplate("TMV_naa_template.pgn");
        if (!tmvTemplate.is_open()) {
            std::cerr << "Failed to open TMV_naa_template.pgn\n";
        } else if (coat.empty()) {
            std::cout << "No TMV coat-protein template for '" << abbrev
                      << "'; TMV_naa.pgn not written.\n";
        } else {
            std::ostringstream tb; tb << tmvTemplate.rdbuf();
            std::string tc = tb.str();
            auto sub = [&tc](const std::string& from, const std::string& to) {
                size_t pos = 0;
                while ((pos = tc.find(from, pos)) != std::string::npos) {
                    tc.replace(pos, from.length(), to); pos += to.length();
                }
            };
            sub("{{COAT_PDB}}", coat);
            sub("{{NTERM}}", ntermSlot);
            std::ofstream out("TMV_naa.pgn");
            if (out.is_open()) {
                out << tc;
                std::cout << "TMV_naa.pgn written for " << coat << "\n";
            }
        }
    }

    return true;
}

void FileProcessor::ResetPgnFile() {
    for (const char* x : {"a", "b", "c"}) {
        std::string templateName = std::string("fix_") + x + "_template.pgn";
        std::string targetName   = std::string("fix_") + x + ".pgn";
        std::ifstream templateFile(templateName);
        if (!templateFile.is_open()) {
            std::cerr << "Failed to open " << templateName << "\n";
            continue;
        }
        std::ofstream targetFile(targetName);
        targetFile << templateFile.rdbuf();
    }
    {
        std::ifstream t("TMV_naa_template.pgn");
        if (t.is_open()) { std::ofstream o("TMV_naa.pgn"); o << t.rdbuf(); }
    }
    std::cout << "Reset fix_a/b/c.pgn and TMV_naa.pgn from templates\n";
}
