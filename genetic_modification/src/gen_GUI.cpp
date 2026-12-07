#include <wx/wx.h>
#include <wx/progdlg.h>
#include <wx/notebook.h>
#include <wx/filename.h>
#include <wx/filefn.h>
#include <wx/utils.h>
#include <wx/log.h>
#include <wx/thread.h>
#include "FileProcessor.h" // Include your custom file processing class
#include <cstdlib> // for system()
#include <string>
#include <fstream>
#include <sstream>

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

// Locating NAMD, in the same spirit: the EVIVLP_NAMD environment variable,
// then the PATH, then the folders NAMD is usually unpacked into.
static wxString FindNamd()
{
    wxString env;
    if (wxGetEnv("EVIVLP_NAMD", &env) && wxFileExists(env)) return env;
    wxPathList pl;
    pl.AddEnvList("PATH");
    wxString p = pl.FindAbsoluteValidPath("namd3");
    if (p.IsEmpty()) p = pl.FindAbsoluteValidPath("namd2");
    if (!p.IsEmpty()) return p;
    const wxString home = wxGetHomeDir();
    const wxString places[] = { home + "/Downloads/NAMD*", home + "/Applications/NAMD*",
                                "/Applications/NAMD*", "/opt/NAMD*", "/usr/local/NAMD*" };
    for (size_t i = 0; i < sizeof(places) / sizeof(places[0]); i++) {
        p = FirstMatch(places[i], "/namd3");
        if (!p.IsEmpty()) return p;
    }
    return "";  // empty when NAMD was not found
}

// Write `out` from `templ`, with every {{STEM}} replaced by the structure's
// base name ("capsid" for Qbeta, "rod" for TMV).
// Number of residues in a PDB file (chain + residue number + insertion code).
static int CountResidues(const wxString& pdb)
{
    std::ifstream in(pdb.ToStdString());
    std::string line, last;
    int n = 0;
    while (std::getline(in, line)) {
        if (line.compare(0, 4, "ATOM") != 0 && line.compare(0, 6, "HETATM") != 0) continue;
        if (line.size() < 27) continue;
        const std::string key = line.substr(21, 6);
        if (key != last) { n++; last = key; }
    }
    return n;
}

static bool RenderTemplate(const wxString& templ, const wxString& out, const wxString& stem)
{
    std::ifstream in(templ.ToStdString());
    if (!in) return false;
    std::ostringstream buf;
    buf << in.rdbuf();
    wxString text(buf.str());
    text.Replace("{{STEM}}", stem);
    std::ofstream o(out.ToStdString());
    if (!o) return false;
    o << text.ToStdString();
    return o.good();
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
    wxString namdCmd;       // resolved at startup, see FindNamd()
    wxNotebook* notebook;

    // Panel 1 controls
    wxComboBox* vlpComboBox;
    wxButton* selectProteinBtn;
    wxButton* processPDBBtn;
    // Advanced placement settings; the defaults reproduce the published search
    wxTextCtrl* seedCtrl;
    wxTextCtrl* cutoffCtrl;
    wxTextCtrl* maxOrientCtrl;
    wxTextCtrl* radiusCtrl;
    wxButton* defaultsBtn;
    // Panel 2 controls
    wxComboBox* selectNumberCombo;
    wxButton* selectNumberBtn;
    wxButton* displayPDBBtn;
    wxButton* minimizeBtn;
    wxButton* solvateBtn;
    wxButton* displayZIPBtn;

    void OnSelectVLP(wxCommandEvent& event);
    void OnSelectProtein(wxCommandEvent& event);
    void OnProcessPDB(wxCommandEvent& event);
    void OnPlacementDefaults(wxCommandEvent& event);
    void SetPlacementDefaults();
    bool WritePlacementSettings();
    void OnSelectNumber(wxCommandEvent& event);
    void OnDisplayPDB(wxCommandEvent& event);
    void OnMinimizeFusion(wxCommandEvent& event);
    void OnSolvateMinimize(wxCommandEvent& event);
    void OnZipFiles(wxCommandEvent& event);

    bool RunStep(const wxString& command, const wxString& what);
    bool HaveFiles(const wxArrayString& files, const wxString& hint);
    bool HaveVmd();
    bool HaveNamd();
    wxString Stem() const;          // "capsid" (Qbeta) or "rod" (TMV)
    wxString PgnFile() const;       // the psfgen script 'Run Selected Option' writes
    wxString NamdWithCores() const;
    void RemoveDerived(bool alsoBuilt);
    bool LaunchViewer(const wxString& coordinates);

public:
    MyFrame(const wxString& title);
};

wxIMPLEMENT_APP(MyApp);

bool MyApp::OnInit() {
    MyFrame* frame = new MyFrame("EVI genetic modification (evi-gen)");
    frame->Show(true);
    return true;
}

MyFrame::MyFrame(const wxString& title)
    : wxFrame(NULL, wxID_ANY, title, wxDefaultPosition, wxSize(400, 480)) {

    vmdCmd = FindVmd();
    namdCmd = FindNamd();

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

    // Advanced placement settings. 'Process PDB' writes them to
    // placement_settings.txt, which the placement program reads. The values
    // shown at start-up are the ones the published results were made with.
    new wxStaticText(panel1, wxID_ANY, "Advanced placement settings", wxPoint(50, 185));
    new wxStaticText(panel1, wxID_ANY, "Random seed", wxPoint(50, 214));
    seedCtrl = new wxTextCtrl(panel1, wxID_ANY, "", wxPoint(240, 210), wxSize(100, 24));
    new wxStaticText(panel1, wxID_ANY, "Steric cutoff (A)", wxPoint(50, 244));
    cutoffCtrl = new wxTextCtrl(panel1, wxID_ANY, "", wxPoint(240, 240), wxSize(100, 24));
    new wxStaticText(panel1, wxID_ANY, "Scored orientations (max)", wxPoint(50, 274));
    maxOrientCtrl = new wxTextCtrl(panel1, wxID_ANY, "", wxPoint(240, 270), wxSize(100, 24));
    new wxStaticText(panel1, wxID_ANY, "Boundary radius (A)", wxPoint(50, 304));
    radiusCtrl = new wxTextCtrl(panel1, wxID_ANY, "", wxPoint(240, 300), wxSize(100, 24));
    defaultsBtn = new wxButton(panel1, wxID_ANY, "Restore defaults",
                               wxPoint(50, 338), wxSize(200, 30));
    SetPlacementDefaults();
    // Add panel to notebook
    notebook->AddPage(panel1, "VLP && Protein Selection");

    // ===== PANEL 2: Processing Options =====
    wxPanel* panel2 = new wxPanel(notebook, wxID_ANY);

    // Select Number with dropdown
    wxArrayString numChoices;
    numChoices.Add("6");
    numChoices.Add("12");
    numChoices.Add("20");
    numChoices.Add("All (60)");   // short added chains only, see OnSelectNumber
    selectNumberCombo = new wxComboBox(panel2, wxID_ANY, "Select Number",
                                       wxPoint(50, 50), wxSize(200, 30),
                                       numChoices, wxCB_READONLY);
    selectNumberBtn = new wxButton(panel2, wxID_ANY, "Run Selected Option",
                                   wxPoint(50, 90), wxSize(200, 30));

    // Display PDB button
    displayPDBBtn = new wxButton(panel2, wxID_ANY, "Display PDB",
                                 wxPoint(50, 130), wxSize(200, 30));

    // Close the new peptide bonds with the capsid held in place (NAMD, no water)
    minimizeBtn = new wxButton(panel2, wxID_ANY, "Minimize Fusion",
                               wxPoint(50, 170), wxSize(200, 30));

    // Water box, ions, then minimization of the whole solvated system
    solvateBtn = new wxButton(panel2, wxID_ANY, "Solvate and Minimize",
                              wxPoint(50, 210), wxSize(200, 30));

    // Collect the result files into one zip archive
    displayZIPBtn = new wxButton(panel2, wxID_ANY, "Get Files",
                                 wxPoint(50, 250), wxSize(200, 30));

    // Add panel to notebook
    notebook->AddPage(panel2, "Processing");

    // Bind events
    vlpComboBox->Bind(wxEVT_COMBOBOX, &MyFrame::OnSelectVLP, this);
    selectProteinBtn->Bind(wxEVT_BUTTON, &MyFrame::OnSelectProtein, this);
    processPDBBtn->Bind(wxEVT_BUTTON, &MyFrame::OnProcessPDB, this);
    defaultsBtn->Bind(wxEVT_BUTTON, &MyFrame::OnPlacementDefaults, this);
    selectNumberBtn->Bind(wxEVT_BUTTON, &MyFrame::OnSelectNumber, this);
    displayPDBBtn->Bind(wxEVT_BUTTON, &MyFrame::OnDisplayPDB, this);
    minimizeBtn->Bind(wxEVT_BUTTON, &MyFrame::OnMinimizeFusion, this);
    solvateBtn->Bind(wxEVT_BUTTON, &MyFrame::OnSolvateMinimize, this);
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

bool MyFrame::HaveVmd() {
    if (!vmdCmd.IsEmpty() && wxFileExists(vmdCmd)) return true;
    wxMessageBox("VMD was not found.\n\nInstall VMD 1.9.4 or later in /Applications "
                 "(https://www.ks.uiuc.edu/Research/vmd/), or set the EVIVLP_VMD environment "
                 "variable to the vmd program, then restart this GUI.",
                 "VMD not found", wxOK | wxICON_ERROR);
    return false;
}

bool MyFrame::HaveNamd() {
    if (!namdCmd.IsEmpty() && wxFileExists(namdCmd)) return true;
    wxMessageBox("NAMD was not found.\n\nUnpack NAMD 3 into ~/Downloads or /Applications "
                 "(https://www.ks.uiuc.edu/Research/namd/), or set the EVIVLP_NAMD environment "
                 "variable to the namd3 program, then restart this GUI.",
                 "NAMD not found", wxOK | wxICON_ERROR);
    return false;
}

wxString MyFrame::Stem() const    { return selectedVLP == "QBeta" ? "capsid" : "rod"; }
wxString MyFrame::PgnFile() const { return selectedVLP == "QBeta" ? "QB_capsid.pgn" : "TMV_capsid.pgn"; }

// NAMD on every processor core of this computer.
wxString MyFrame::NamdWithCores() const {
    int cores = wxThread::GetCPUCount();
    if (cores < 1) cores = 1;
    return ShellQuote(namdCmd) + wxString::Format(" +p%d", cores);
}

// Results of the later steps describe the structure they were made from, so
// they are removed whenever that structure is rebuilt. alsoBuilt removes the
// built structure itself as well.
void MyFrame::RemoveDerived(bool alsoBuilt) {
    const wxString stem = Stem();
    wxArrayString names;
    if (alsoBuilt) { names.Add(stem + ".psf"); names.Add(stem + ".pdb"); }
    const char* later[] = { "_fix.pdb", "_min.coor", "_min.pdb", "_min.vel", "_min.xsc", "_min.log",
                            "_fusion_report.txt",
                            "_water.psf", "_water.pdb", "_water.log", "_wb.psf", "_wb.pdb", "_wb.log",
                            "_wb_cell.namd", "_wb_min.coor", "_wb_min.vel", "_wb_min.xsc",
                            "_wb_min.dcd", "_wb_min.xst", "_wb_min.log" };
    for (size_t i = 0; i < sizeof(later) / sizeof(later[0]); i++) names.Add(stem + later[i]);
    for (size_t i = 0; i < names.GetCount(); i++) {
        if (wxFileExists(names[i])) wxRemoveFile(names[i]);
    }
}

// Open a structure in VMD without waiting, so the GUI stays usable while the
// VMD window is open. `coordinates` is the PDB to show on top of <stem>.psf.
bool MyFrame::LaunchViewer(const wxString& coordinates) {
    const wxString tcl = (selectedVLP == "QBeta") ? "load_capsid.tcl" : "load_rod.tcl";
    const std::string view = (ShellQuote(vmdCmd) + " -e " + tcl + " -args " + coordinates).ToStdString();
    const char* argv[] = { "/bin/sh", "-c", view.c_str(), nullptr };
    if (wxExecute(argv, wxEXEC_ASYNC) <= 0) {
        wxMessageBox("Error: Failed to start VMD for the visualization.");
        return false;
    }
    return true;
}

void MyFrame::OnSelectVLP(wxCommandEvent& event) {
    selectedVLP = vlpComboBox->GetStringSelection();
    // The boundary differs per VLP: a sphere of radius 122 A for the Qbeta
    // capsid, a cylinder of radius 76 A for the TMV rod.
    radiusCtrl->SetValue(selectedVLP == "TMV" ? "76.0" : "122.0");
    wxMessageBox("Selected VLP: " + selectedVLP);
}

// The values the placement programs use when no settings file is present.
void MyFrame::SetPlacementDefaults() {
    seedCtrl->SetValue("-873");
    cutoffCtrl->SetValue("0.50");
    maxOrientCtrl->SetValue("100");
    radiusCtrl->SetValue(selectedVLP == "TMV" ? "76.0" : "122.0");
}

void MyFrame::OnPlacementDefaults(wxCommandEvent& event) {
    SetPlacementDefaults();
}

// Check the four settings and write placement_settings.txt for the placement
// program. Returns false, with a message, if a value cannot be used.
bool MyFrame::WritePlacementSettings() {
    long seed = 0, maxOrient = 0;
    double cutoff = 0.0, radius = 0.0;
    wxString problem;
    if (!seedCtrl->GetValue().Trim().Trim(false).ToLong(&seed))
        problem = "Random seed must be a whole number.";
    else if (!cutoffCtrl->GetValue().Trim().Trim(false).ToCDouble(&cutoff) || cutoff <= 0.0)
        problem = "Steric cutoff must be a number greater than 0.";
    else if (!maxOrientCtrl->GetValue().Trim().Trim(false).ToLong(&maxOrient) || maxOrient < 1)
        problem = "Scored orientations must be a whole number of at least 1.";
    else if (!radiusCtrl->GetValue().Trim().Trim(false).ToCDouble(&radius) || radius <= 0.0)
        problem = "Boundary radius must be a number greater than 0.";
    if (!problem.IsEmpty()) {
        wxMessageBox(problem + "\n\n'Restore defaults' puts back the standard values.",
                     "Placement settings", wxOK | wxICON_ERROR);
        return false;
    }
    std::ofstream out("placement_settings.txt");
    if (!out) {
        wxMessageBox("Could not write placement_settings.txt in the run folder.",
                     "Placement settings", wxOK | wxICON_ERROR);
        return false;
    }
    out << "# Placement settings used by 'Process PDB' (written by the GUI).\n"
        << "# Defaults: seed -873, cutoff 0.50, max_orientations 100,\n"
        << "# boundary_radius 122.0 (Qbeta sphere) or 76.0 (TMV cylinder).\n"
        << "seed " << seed << "\n"
        << "cutoff " << cutoff << "\n"
        << "max_orientations " << maxOrient << "\n"
        << "boundary_radius " << radius << "\n";
    return true;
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

    // The placement program reads its settings from placement_settings.txt.
    if (!WritePlacementSettings()) return;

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

    // "All (60)" places a copy on every A-conformer subunit. The placement
    // search checks each copy against the capsid only, not against the other
    // copies, and neighbouring copies of a longer chain overlap. Offer it for
    // chains shorter than MAX_RESIDUES_FOR_ALL residues; warn otherwise.
    const int MAX_RESIDUES_FOR_ALL = 50;
    if (qbeta && selectedNumber.StartsWith("All")) {
        const int nres = CountResidues(selectedPDB);
        if (nres >= MAX_RESIDUES_FOR_ALL) {
            wxString msg = wxString::Format(
                "'All (60)' is meant for peptides shorter than %d residues; this one has %d.\n\n"
                "Neighbouring copies will overlap, because the placement search does not check "
                "the copies against each other. 'Minimize Fusion' may not separate them.\n\n"
                "Continue anyway?", MAX_RESIDUES_FOR_ALL, nres);
            if (wxMessageBox(msg, "Too long for All (60)", wxYES_NO | wxNO_DEFAULT | wxICON_WARNING) != wxYES)
                return;
        }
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

    // A new psfgen script makes every structure built from the old one stale.
    RemoveDerived(true);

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

    const wxString pgnFile = PgnFile();
    const wxString stem = Stem();
    const wxString psfFile = stem + ".psf";

    if (!wxFileExists(pgnFile)) {
        wxMessageBox("Run 'Run Selected Option' first: " + pgnFile + " has not been written.");
        return;
    }
    wxArrayString needed;
    needed.Add("top_all36_prot.rtf");
    if (!HaveFiles(needed, "Run ./setup.sh from the eviVLP repository; it copies the CHARMM36m files into the run folder."))
        return;
    if (!HaveVmd()) return;

    // First command: build the structure with psfgen. The log is kept, because
    // psfgen reports problems there rather than through its exit code.
    const wxString logFile = pgnFile.BeforeLast('.') + "_psfgen.log";
    RemoveDerived(true);
    wxString cmd1 = ShellQuote(vmdCmd) + " -dispdev text -e " + pgnFile + " > " + logFile + " 2>&1";
    if (!RunStep(cmd1, "Building the structure with psfgen (" + pgnFile + ")")) return;
    if (!wxFileExists(psfFile) || !wxFileExists(stem + ".pdb")) {
        wxMessageBox("psfgen did not write " + psfFile + ". See " + logFile + " in the run folder.",
                     "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // Second command: open the result in VMD.
    LaunchViewer(stem + ".pdb");
}

// "Minimize Fusion". The added protein is placed 6 A away from the coat
// protein's C-terminus, so each new peptide bond starts about 6 A long. This
// step closes those bonds: NAMD minimizes the added proteins, the last three
// residues of the coat proteins that carry them, and the atoms psfgen guessed,
// with every other atom fixed where the assembled structure has it. No water.
void MyFrame::OnMinimizeFusion(wxCommandEvent& event) {
    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }
    const wxString stem = Stem();
    const wxString pgnFile = PgnFile();

    if (!wxFileExists(stem + ".psf") || !wxFileExists(stem + ".pdb") || !wxFileExists(pgnFile)) {
        wxMessageBox("Run 'Display PDB' first: it builds " + stem + ".psf and " + stem + ".pdb.");
        return;
    }
    wxArrayString needed;
    needed.Add("par_all36m_prot.prm");
    needed.Add("fusion_fixed_atoms.py");
    needed.Add("fusion_report.py");
    needed.Add("minimize_fusion_template.conf");
    if (!HaveFiles(needed, "Run ./setup.sh from the eviVLP repository to lay out the run folder."))
        return;
    if (!HaveNamd()) return;

    RemoveDerived(false);

    // 1. Which atoms move and which stay fixed.
    if (!RunStep("python3 fusion_fixed_atoms.py " + stem + " " + pgnFile, "Choosing the atoms to minimize"))
        return;

    // 2. The NAMD configuration for this structure.
    if (!RenderTemplate("minimize_fusion_template.conf", "minimize_fusion.conf", stem)) {
        wxMessageBox("Could not write minimize_fusion.conf.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // 3. Minimize. NAMD's log is kept in the run folder.
    const wxString logFile = stem + "_min.log";
    if (!RunStep(NamdWithCores() + " minimize_fusion.conf > " + logFile + " 2>&1",
                 "The minimization (NAMD; see " + logFile + ")"))
        return;
    if (!wxFileExists(stem + "_min.coor")) {
        wxMessageBox("NAMD did not write " + stem + "_min.coor. See " + logFile + " in the run folder.",
                     "Step failed", wxOK | wxICON_ERROR);
        return;
    }
    // binaryoutput is off, so the .coor file is a PDB file; give it that name.
    wxCopyFile(stem + "_min.coor", stem + "_min.pdb");

    // 4. Measure the new peptide bonds. fusion_report.py exits 1 when one is
    //    still longer than 1.6 A.
    const wxString report = stem + "_fusion_report.txt";
    int rc;
    {
        wxBusyCursor busy;
        rc = system(("python3 fusion_report.py " + stem + "_min.pdb " + pgnFile + " > " + report + " 2>&1").mb_str());
    }
    wxString text;
    {
        std::ifstream in(report.ToStdString());
        std::ostringstream buf;
        buf << in.rdbuf();
        text = wxString(buf.str());
    }
    if (rc != 0) {
        wxMessageBox("The minimization finished, but the new peptide bonds did not all close:\n\n" + text +
                     "\nLook at " + stem + "_min.pdb before using it. The added protein may be caught "
                     "on the capsid surface; a different orientation ('Process PDB' again) can help.",
                     "Check the structure", wxOK | wxICON_WARNING);
        return;
    }
    if (wxMessageBox(text + "\nMinimized structure: " + stem + "_min.pdb (use it with " + stem + ".psf).\n\n"
                     "Open it in VMD?", "Minimization finished", wxYES_NO | wxICON_INFORMATION) == wxYES) {
        if (HaveVmd()) LaunchViewer(stem + "_min.pdb");
    }
}

// "Solvate and Minimize". Water box and ions around the minimized structure
// (VMD solvate and autoionize), then minimization and a short run of the whole
// periodic system with nothing fixed (NAMD).
void MyFrame::OnSolvateMinimize(wxCommandEvent& event) {
    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }
    const wxString stem = Stem();

    if (!wxFileExists(stem + ".psf") || !wxFileExists(stem + "_min.pdb")) {
        wxMessageBox("Run 'Minimize Fusion' first: the water is built around " + stem + "_min.pdb.");
        return;
    }
    wxArrayString needed;
    needed.Add("par_all36m_prot.prm");
    needed.Add("par_water_ions.inp");
    needed.Add("capsid_cell.py");
    needed.Add("solvate_template.tcl");
    needed.Add("minimize_solvated_template.conf");
    if (!HaveFiles(needed, "Run ./setup.sh from the eviVLP repository to lay out the run folder."))
        return;
    if (!HaveVmd() || !HaveNamd()) return;

    const wxString size = (selectedVLP == "QBeta")
        ? "The solvated Qbeta capsid is about 3 million atoms."
        : "The solvated TMV rod is several hundred thousand atoms.";
    if (wxMessageBox(size + " Building the water box takes several minutes, and the minimization "
                     "that follows can take hours on a desktop computer. The GUI window does not "
                     "respond until both have finished.\n\nContinue?",
                     "Solvate and Minimize", wxYES_NO | wxICON_QUESTION) != wxYES)
        return;

    // Remove the results of an earlier solvation, so a step that fails cannot
    // be mistaken for one that worked.
    const char* old[] = { "_water.psf", "_water.pdb", "_water.log", "_wb.psf", "_wb.pdb", "_wb.log",
                          "_wb_cell.namd", "_wb_min.coor", "_wb_min.vel", "_wb_min.xsc",
                          "_wb_min.dcd", "_wb_min.xst", "_wb_min.log" };
    for (size_t i = 0; i < sizeof(old) / sizeof(old[0]); i++) {
        if (wxFileExists(stem + old[i])) wxRemoveFile(stem + old[i]);
    }

    // 1. Water and ions.
    if (!RenderTemplate("solvate_template.tcl", "solvate.tcl", stem)) {
        wxMessageBox("Could not write solvate.tcl.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }
    const wxString solvLog = stem + "_wb.log";
    if (!RunStep(ShellQuote(vmdCmd) + " -dispdev text -e solvate.tcl > " + solvLog + " 2>&1",
                 "Adding water and ions (VMD; see " + solvLog + ")"))
        return;
    if (!wxFileExists(stem + "_wb.psf") || !wxFileExists(stem + "_wb.pdb")) {
        wxMessageBox("VMD did not write " + stem + "_wb.psf and " + stem + "_wb.pdb. See " + solvLog +
                     " in the run folder.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    // 2. The periodic cell, read from the solvated structure itself.
    if (!RunStep("python3 capsid_cell.py " + stem + "_wb.pdb", "Reading the periodic cell")) return;

    // 3. Minimize and run briefly.
    if (!RenderTemplate("minimize_solvated_template.conf", "minimize_solvated.conf", stem)) {
        wxMessageBox("Could not write minimize_solvated.conf.", "Step failed", wxOK | wxICON_ERROR);
        return;
    }
    const wxString logFile = stem + "_wb_min.log";
    if (!RunStep(NamdWithCores() + " minimize_solvated.conf > " + logFile + " 2>&1",
                 "The solvated minimization (NAMD; see " + logFile + ")"))
        return;
    if (!wxFileExists(stem + "_wb_min.coor")) {
        wxMessageBox("NAMD did not write " + stem + "_wb_min.coor. See " + logFile + " in the run folder.",
                     "Step failed", wxOK | wxICON_ERROR);
        return;
    }

    wxMessageBox("Solvated system: " + stem + "_wb.psf and " + stem + "_wb.pdb.\n"
                 "After minimization: " + stem + "_wb_min.coor (coordinates) and " + stem +
                 "_wb_min.xsc (periodic cell).\n\n'Get Files' collects them.",
                 "Solvate and Minimize finished", wxOK | wxICON_INFORMATION);
}

void MyFrame::OnZipFiles(wxCommandEvent& event)
{
    if (selectedVLP.IsEmpty()) {
        wxMessageBox("Please select a VLP type first.");
        return;
    }

    // The files 'Display PDB' wrote for the selected VLP...
    const wxString stem = Stem();
    wxArrayString filesToZip;
    filesToZip.Add(stem + ".psf");
    filesToZip.Add(stem + ".pdb");
    if (!HaveFiles(filesToZip, "Run 'Display PDB' first; it builds these files."))
        return;
    // ...and the results of the two minimization steps, when they were run.
    const char* optional[] = { "_min.pdb", "_fusion_report.txt",
                               "_wb.psf", "_wb.pdb", "_wb_min.coor", "_wb_min.xsc" };
    for (size_t i = 0; i < sizeof(optional) / sizeof(optional[0]); i++) {
        if (wxFileExists(stem + optional[i])) filesToZip.Add(stem + optional[i]);
    }
    // ...and the placement settings the structure was built with.
    if (wxFileExists("placement_settings.txt")) filesToZip.Add("placement_settings.txt");

    // Create timestamp for unique filename
    wxDateTime now = wxDateTime::Now();
    wxString timestamp = now.Format("%Y%m%d_%H%M%S");
    wxString zipFileName = stem + "_files_" + timestamp + ".zip";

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
