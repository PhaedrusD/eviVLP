#include <wx/wx.h>
#include <wx/progdlg.h>
#include <wx/notebook.h>
#include <wx/filename.h>
#include <wx/filefn.h>
#include <wx/utils.h>
#include <wx/log.h>
#include "FileProcessor.h" // Include your custom file processing class
#include <cstdlib> // for system()
#include <string>

// ---------------------------------------------------------------------------
// Locating VMD. Same order as the chemical-modification GUI: the EVIVLP_VMD
// environment variable, then the PATH, then the usual macOS install folders.
// Nothing is hard-coded to one VMD version or one processor type.
// ---------------------------------------------------------------------------
static wxString ShellQuote(const wxString& path)
{
    wxString q = path;
    q.Replace("\"", "\\\"");
    return "\"" + q + "\"";
}

static wxString FirstMatch(const wxString& pattern, const wxString& suffix = "")
{
    // wxFindFirstFile logs an error dialog when the parent folder is absent,
    // so check the folder first and silence the rest.
    if (!wxDirExists(wxFileName(pattern).GetPath())) return "";
    wxLogNull quiet;
    wxString hit = wxFindFirstFile(pattern, wxDIR | wxFILE);
    wxString best;
    while (!hit.IsEmpty()) {
        wxString cand = hit + suffix;
        if (wxFileExists(cand) && (best.IsEmpty() || cand > best)) best = cand; // newest version sorts last
        hit = wxFindNextFile();
    }
    return best;
}

static wxString FindVmd()
{
    wxString env;
    if (wxGetEnv("EVIVLP_VMD", &env) && wxFileExists(env)) return env;
    wxPathList pl;
    pl.AddEnvList("PATH");
    wxString p = pl.FindAbsoluteValidPath("vmd");
    if (!p.IsEmpty()) return p;
    p = FirstMatch("/Applications/VMD*.app", "/Contents/MacOS/startup.command.csh");
    if (!p.IsEmpty()) return p;
    p = FirstMatch(wxGetHomeDir() + "/Applications/VMD*.app", "/Contents/MacOS/startup.command.csh");
    return p;   // empty when VMD was not found
}

class MyApp : public wxApp {
public:
    virtual bool OnInit();
};

class MyFrame : public wxFrame {
private:
    wxString selectedPDB;
    wxString selectedVLP;
    wxString selectedNumber;
    wxString vmdCmd;        // resolved at startup, see FindVmd()
    wxNotebook* notebook;

    // Panel 1 controls
    wxComboBox* vlpComboBox;
    wxButton* selectProteinBtn;
    wxButton* processPDBBtn;
    // Panel 2 controls
    wxComboBox* selectNumberCombo;
    wxButton* selectNumberBtn;
    wxButton* displayPDBBtn;
    wxButton* displayZIPBtn;

    void OnSelectVLP(wxCommandEvent& event);
    void OnSelectProtein(wxCommandEvent& event);
    void OnProcessPDB(wxCommandEvent& event);
    void OnSelectNumber(wxCommandEvent& event);
    void OnDisplayPDB(wxCommandEvent& event);
    void OnZipFiles(wxCommandEvent& event);

    bool RunStep(const wxString& command, const wxString& what);
    bool HaveFiles(const wxArrayString& files, const wxString& hint);

public:
    MyFrame(const wxString& title);
};

wxIMPLEMENT_APP(MyApp);

bool MyApp::OnInit() {
    MyFrame* frame = new MyFrame("VLP Genetic Modification");
    frame->Show(true);
    return true;
}

MyFrame::MyFrame(const wxString& title)
    : wxFrame(NULL, wxID_ANY, title, wxDefaultPosition, wxSize(400, 400)) {

    vmdCmd = FindVmd();

    // Create notebook for panels
    notebook = new wxNotebook(this, wxID_ANY);

    // ===== PANEL 1: VLP and Protein Selection =====
    wxPanel* panel1 = new wxPanel(notebook, wxID_ANY);

    // VLP Selection Label and Dropdown
    new wxStaticText(panel1, wxID_ANY, "Select VLP Type:", wxPoint(50, 20));
    wxArrayString vlpChoices;
    vlpChoices.Add("TMV");
    vlpChoices.Add("QBeta");
    vlpComboBox = new wxComboBox(panel1, wxID_ANY, "Select VLP",
                                 wxPoint(50, 45), wxSize(200, 30),
                                 vlpChoices, wxCB_READONLY);

    // Select Protein Button
    selectProteinBtn = new wxButton(panel1, wxID_ANY, "Select Protein File",
                                    wxPoint(50, 95), wxSize(200, 30));

        // Process PDB button
    processPDBBtn = new wxButton(panel1, wxID_ANY, "Process PDB",
                                 wxPoint(50, 135), wxSize(200, 30));
    // Add panel to notebook
    notebook->AddPage(panel1, "VLP & Protein Selection");

    // ===== PANEL 2: Processing Options =====
    wxPanel* panel2 = new wxPanel(notebook, wxID_ANY);

    // Select Number with dropdown
    wxArrayString numChoices;
    numChoices.Add("6");
    numChoices.Add("12");
    numChoices.Add("20");
    numChoices.Add("All");
    selectNumberCombo = new wxComboBox(panel2, wxID_ANY, "Select Number",
                                       wxPoint(50, 50), wxSize(200, 30),
                                       numChoices, wxCB_READONLY);
    selectNumberBtn = new wxButton(panel2, wxID_ANY, "Run Selected Option",
                                   wxPoint(50, 90), wxSize(200, 30));

    // Display PDB button
    displayPDBBtn = new wxButton(panel2, wxID_ANY, "Display PDB",
                                 wxPoint(50, 130), wxSize(200, 30));

        // Process PDB button
    displayZIPBtn = new wxButton(panel2, wxID_ANY, "Get Files",
                                 wxPoint(50, 170), wxSize(200, 30));

    // Add panel to notebook
    notebook->AddPage(panel2, "Processing");

    // Bind events
    vlpComboBox->Bind(wxEVT_COMBOBOX, &MyFrame::OnSelectVLP, this);
    selectProteinBtn->Bind(wxEVT_BUTTON, &MyFrame::OnSelectProtein, this);
    processPDBBtn->Bind(wxEVT_BUTTON, &MyFrame::OnProcessPDB, this);
    selectNumberBtn->Bind(wxEVT_BUTTON, &MyFrame::OnSelectNumber, this);
    displayPDBBtn->Bind(wxEVT_BUTTON, &MyFrame::OnDisplayPDB, this);
    displayZIPBtn->Bind(wxEVT_BUTTON, &MyFrame::OnZipFiles, this);
}

// Run one external step and say so if it fails. The step's own output goes to
// the Terminal window the GUI was started from.
bool MyFrame::RunStep(const wxString& command, const wxString& what) {
    wxBusyCursor busy;
    int rc = system(command.mb_str());
    if (rc != 0) {
        wxMessageBox(what + " failed.\n\nCommand: " + command +
                     "\n\nThe program's output is in the Terminal window the GUI was started from.",
                     "Step failed", wxOK | wxICON_ERROR);
        return false;
    }
    return true;
}

// Every file a step reads must be in the run folder before the step starts.
bool MyFrame::HaveFiles(const wxArrayString& files, const wxString& hint) {
    wxString missing;
    for (size_t i = 0; i < files.GetCount(); i++) {
        if (!wxFileExists(files[i])) missing += "  " + files[i] + "\n";
    }
    if (missing.IsEmpty()) return true;
    wxMessageBox("Missing from the run folder:\n" + missing + "\n" + hint,
                 "Missing files", wxOK | wxICON_ERROR);
    return false;
}

void MyFrame::OnSelectVLP(wxCommandEvent& event) {
    selectedVLP = vlpComboBox->GetStringSelection();
    wxMessageBox("Selected VLP: " + selectedVLP);
}

void MyFrame::OnSelectProtein(wxCommandEvent& event) {
    wxFileDialog openFileDialog(this, _("Select PDB file"), "", "",
                                "PDB files (*.pdb)|*.pdb", wxFD_OPEN | wxFD_FILE_MUST_EXIST);

    if (openFileDialog.ShowModal() == wxID_CANCEL)
        return;

    selectedPDB = openFileDialog.GetPath();
    wxMessageBox("Selected Protein File: " + selectedPDB);
}

void MyFrame::OnProcessPDB(wxCommandEvent& event) {
    if (selectedPDB.IsEmpty()) {
        wxMessageBox("Please select a PDB file first.");
        return;
    }

    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }

    const bool qbeta = (selectedVLP == "QBeta");

    // The coat protein the new protein is attached to, the surrounding
    // structure it must not collide with, and the placement program differ
    // per VLP: a sphere boundary for the Qbeta capsid, a cylinder for the TMV rod.
    wxArrayString needed;
    if (qbeta) {
        needed.Add("QB_ready.pdb");
        needed.Add("partial_capsid.xyz");
        needed.Add("Patch_orient_QB_template.py");
        needed.Add("rotate");
    } else {
        needed.Add("TMV_template.pdb");
        needed.Add("TMV_rod.xyz");
        needed.Add("Patch_orient_TMV_template.py");
        needed.Add("rotate_TMV");
    }
    needed.Add("rotate_protein.py");
    if (!HaveFiles(needed, "Run ./setup.sh from the eviVLP repository to lay out and build the run folder."))
        return;

    // Remove the previous run's results, so a step that fails cannot be
    // mistaken for one that worked.
    const char* stale[] = { "P1.pdb", "P1.xyz", "P2.pdb", "P2.xyz", "P2_nu.pdb", "rotation_matrix.txt" };
    for (size_t i = 0; i < sizeof(stale) / sizeof(stale[0]); i++) {
        if (wxFileExists(stale[i])) wxRemoveFile(stale[i]);
    }

    // Create FileProcessor instance
    FileProcessor processor;

    // Extract base name from the selected PDB file
    wxString baseName = selectedPDB.BeforeLast('.');

    // 1. Translate the new protein so its N-terminus meets the coat protein's C-terminus.
    const std::string orient = qbeta ? "Patch_orient_QB.py" : "Patch_orient_TMV.py";
    processor.ResetPythonFile(orient);   // start from the template even if an earlier run was interrupted
    processor.ProcessPythonFileWithResidue(orient, baseName.ToStdString(), selectedPDB.ToStdString());
    bool ok = RunStep("python3 " + wxString(orient), "Aligning the protein to the coat protein");
    processor.ResetPythonFile(orient);
    if (!ok) return;
    if (!wxFileExists("P2.xyz")) {
        wxMessageBox("The alignment step did not write P2.xyz.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // 2. Search for an orientation that clears the capsid.
    if (!RunStep(qbeta ? "./rotate" : "./rotate_TMV", "The placement search")) return;
    if (!wxFileExists("rotation_matrix.txt")) {
        wxMessageBox("The placement search did not write rotation_matrix.txt.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // 3. Apply the chosen rotation to the full PDB.
    if (!RunStep("python3 rotate_protein.py", "Rotating the protein")) return;
    if (!wxFileExists("P2_nu.pdb")) {
        wxMessageBox("The rotation step did not write P2_nu.pdb.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    wxMessageBox("PDB processing completed successfully.");
}

void MyFrame::OnSelectNumber(wxCommandEvent& event) {
    selectedNumber = selectNumberCombo->GetStringSelection();

    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }
    if (selectedPDB.IsEmpty()) {
        wxMessageBox("Please select the protein file first (first tab).");
        return;
    }
    if (!wxFileExists("P2_nu.pdb")) {
        wxMessageBox("Run 'Process PDB' on the first tab before this step.");
        return;
    }

    const bool qbeta = (selectedVLP == "QBeta");
    if (qbeta && selectedNumber.IsEmpty()) {
        wxMessageBox("Choose how many coat proteins carry the added protein.");
        return;
    }

    wxArrayString needed;
    if (qbeta) {
        needed.Add("fix_a.pdb");
        needed.Add("fix_b.pdb");
        needed.Add("fix_c.pdb");
        needed.Add("matrix.txt");
        needed.Add("Qbeta_pgn_writer_template.py");
    } else {
        needed.Add("TMV_template.pdb");
        needed.Add("matrix_TMV.txt");
        needed.Add("TMV_pgn_writer_template.py");
    }
    if (!HaveFiles(needed, "Run ./setup.sh from the eviVLP repository to lay out the run folder."))
        return;

    // Create Capsid
    FileProcessor processor;

    if (qbeta) {
        if (wxFileExists("QB_capsid.pgn")) wxRemoveFile("QB_capsid.pgn");
        if (!RunStep("python3 Qbeta_capsid_maker.py", "Building the capsid subunits")) return;
        processor.ResetQbetaFile();
        processor.ProcessQbetaFile(selectedPDB.ToStdString(), selectedNumber.ToStdString());
        bool ok = RunStep("python3 Qbeta_pgn_writer.py", "Writing the psfgen script");
        processor.ResetQbetaFile();
        if (!ok) return;
        if (!wxFileExists("QB_capsid.pgn")) {
            wxMessageBox("QB_capsid.pgn was not written.", "Step failed", wxOK | wxICON_ERROR);
            return;
        }
    } else {
        if (wxFileExists("TMV_capsid.pgn")) wxRemoveFile("TMV_capsid.pgn");
        if (!RunStep("python3 TMV_capsid_maker.py", "Building the rod subunits")) return;
        processor.ResetTMVFile();
        processor.ProcessTMVFile(selectedPDB.ToStdString());
        bool ok = RunStep("python3 TMV_pgn_writer.py", "Writing the psfgen script");
        processor.ResetTMVFile();
        if (!ok) return;
        if (!wxFileExists("TMV_capsid.pgn")) {
            wxMessageBox("TMV_capsid.pgn was not written.", "Step failed", wxOK | wxICON_ERROR);
            return;
        }
    }

    wxMessageBox("Selected number operations completed.");
}

void MyFrame::OnDisplayPDB(wxCommandEvent& event) {
    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }

    wxString pgnFile, tclFile, psfFile;

    if (selectedVLP == "QBeta") {
        pgnFile = "QB_capsid.pgn";
        tclFile = "load_capsid.tcl";
        psfFile = "capsid.psf";
    } else if (selectedVLP == "TMV") {
        pgnFile = "TMV_capsid.pgn";
        tclFile = "load_rod.tcl";
        psfFile = "rod.psf";
    }

    if (!wxFileExists(pgnFile)) {
        wxMessageBox("Run 'Run Selected Option' first: " + pgnFile + " has not been written.");
        return;
    }
    if (vmdCmd.IsEmpty() || !wxFileExists(vmdCmd)) {
        wxMessageBox("VMD was not found.\n\nInstall VMD 1.9.4 or later in /Applications "
                     "(https://www.ks.uiuc.edu/Research/vmd/), or set the EVIVLP_VMD environment "
                     "variable to the vmd program, then restart this GUI.",
                     "VMD not found", wxOK | wxICON_ERROR);
        return;
    }

    // First command: build the structure with psfgen. The log is kept, because
    // psfgen reports problems there rather than through its exit code.
    const wxString logFile = pgnFile.BeforeLast('.') + "_psfgen.log";
    if (wxFileExists(psfFile)) wxRemoveFile(psfFile);
    wxString cmd1 = ShellQuote(vmdCmd) + " -dispdev text -e " + pgnFile + " > " + logFile + " 2>&1";
    if (!RunStep(cmd1, "Building the structure with psfgen (" + pgnFile + ")")) return;
    if (!wxFileExists(psfFile)) {
        wxMessageBox("psfgen did not write " + psfFile + ". See " + logFile + " in the run folder.",
                     "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // Second command: open the result in VMD. Started without waiting, so the
    // GUI stays usable while the VMD window is open.
    const std::string view = (ShellQuote(vmdCmd) + " -e " + tclFile).ToStdString();
    const char* argv[] = { "/bin/sh", "-c", view.c_str(), nullptr };
    if (wxExecute(argv, wxEXEC_ASYNC) <= 0) {
        wxMessageBox("Error: Failed to start VMD for the visualization.");
        return;
    }
}

void MyFrame::OnZipFiles(wxCommandEvent& event)
{
    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }

    // The files 'Display PDB' wrote for the selected VLP.
    wxArrayString filesToZip;
    if (selectedVLP == "QBeta") {
        filesToZip.Add("capsid.psf");
        filesToZip.Add("capsid.pdb");
    } else {
        filesToZip.Add("rod.psf");
        filesToZip.Add("rod.pdb");
    }
    if (!HaveFiles(filesToZip, "Run 'Display PDB' first; it builds these files."))
        return;
    // The solvated TMV rod is included when the psfgen script produced it.
    if (selectedVLP == "TMV" && wxFileExists("TMV_gen_capsid_wb.psf") && wxFileExists("TMV_gen_capsid_wb.pdb")) {
        filesToZip.Add("TMV_gen_capsid_wb.psf");
        filesToZip.Add("TMV_gen_capsid_wb.pdb");
    }

    // Create timestamp for unique filename
    wxDateTime now = wxDateTime::Now();
    wxString timestamp = now.Format("%Y%m%d_%H%M%S");
    wxString zipFileName = "capsid_files_" + timestamp + ".zip";

    // Build the zip command
    // Using system zip command (available on macOS and Linux)
    wxString command = "zip " + zipFileName;
    wxString listing;
    for (size_t i = 0; i < filesToZip.GetCount(); i++)
    {
        command += " " + filesToZip[i];
        listing += "  " + filesToZip[i] + "\n";
    }

    int result;
    {
        wxBusyCursor busy;
        result = system(command.mb_str());
    }

    if (result == 0 && wxFileExists(zipFileName))
    {
        wxMessageBox("Files compressed to:\n" + zipFileName + "\n\nArchive contains:\n" + listing,
                     "Success", wxOK | wxICON_INFORMATION);

        // Open the directory containing the zip file
        #ifdef __WXMSW__
            wxExecute("explorer /select," + wxGetCwd() + "\\" + zipFileName);
        #elif __WXMAC__
            wxExecute("open -R " + ShellQuote(wxGetCwd() + "/" + zipFileName));
        #elif __WXGTK__
            wxExecute("xdg-open " + ShellQuote(wxGetCwd()));
        #endif
    }
    else
    {
        wxMessageBox("Failed to create zip file. Make sure the zip command is available on your system.",
                     "Error", wxOK | wxICON_ERROR);
    }
}
