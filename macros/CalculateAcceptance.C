
#if defined(__CLING__)
R__ADD_INCLUDE_PATH(.)
#endif
#include "CrossSectionUtils.C"
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TTree.h>
#include <TFile.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>

void CalculateAcceptance(
    int tbin_index = 0,
    TString custom_run_dir = "",
    TString result_file_name = "",
    int maxL = 4,
    double m_min = 0.8,
    double m_max = 2.0,
    int n_bins = 30,
    TString custom_data_dir = "",
    bool force_rebin = false
) {
    if (tbin_index < 0 || tbin_index > 4) {
        cout << "Invalid tbin_index. Please provide a value between 0 and 4:" << endl;
        cout << "  0: t010020" << endl;
        cout << "  1: t020032" << endl;
        cout << "  2: t032050" << endl;
        cout << "  3: t050075" << endl;
        cout << "  4: t075100" << endl;
        return;
    }

    map<int, TString> tbins = {
        {0, "t010020"},
        {1, "t020032"},
        {2, "t032050"},
        {3, "t050075"},
        {4, "t075100"}
    };
    TString tbin_name = tbins[tbin_index];

    CrossSectionConfig config;

    const char* env_repo = gSystem->Getenv("MOMS2AMPS");
    TString repo_root = (env_repo && strlen(env_repo) > 0) ? env_repo : ".";

    // Resolve fit result directory
    TString fit_dir = custom_run_dir;
    if (fit_dir.IsNull()) {
        fit_dir = Form("%s/run/MomentFit_m%03d%03d_FixedCov_Lmax%d_InitValueScale1.0_step1.0/%s/",
                       repo_root.Data(), (int)TMath::Nint(m_min * 100), (int)TMath::Nint(m_max * 100), maxL, tbin_name.Data());
    } else {
        if (!fit_dir.EndsWith("/")) fit_dir += "/";
        if (!fit_dir.Contains(tbin_name)) {
            fit_dir = fit_dir + tbin_name + "/";
        }
    }
    config.fit_result_dir = fit_dir;

    // Auto-detect result ROOT filename if not provided
    if (!result_file_name.IsNull()) {
        config.result_file_name = result_file_name;
    } else {
        double first_bin_center = m_min + 0.5 * (m_max - m_min) / n_bins;
        TString first_fixed_cov = config.fit_result_dir + Form("Mpi0eta%.6f_/ResultsBruMcmcFixedCovariance.root", first_bin_center);
        if (!gSystem->AccessPathName(first_fixed_cov) ||
            config.fit_result_dir.Contains("FixedCov")) {
            config.result_file_name = "ResultsBruMcmcFixedCovariance.root";
        } else {
            config.result_file_name = "ResultsBruMcmcCovariance.root";
        }
    }

    config.analysis_tag = Form("m%03d%03d_maxL%d", (int)TMath::Nint(m_min * 100), (int)TMath::Nint(m_max * 100), maxL);
    config.lmax = TMath::Floor(maxL / 2);
    config.mmax = TMath::Floor(maxL / 2);
    config.nrefl = 2;

    // Data directory with merged weights and binner inputs (prioritize nominal_tbins)
    TString weights_fname = Form("weights_data_merged_%s.root", tbin_name.Data());
    TString input_dir;
    if (!custom_data_dir.IsNull()) {
        input_dir = EnsureTrailingSlash(custom_data_dir);
    } else {
        std::vector<TString> candidate_dirs = {
            Form("%s/data/data/nominal_tbins/", repo_root.Data()),
            Form("%s/data/nominal_tbins/", repo_root.Data()),
        };
        for (const auto& cand : candidate_dirs) {
            if (!gSystem->AccessPathName(cand + weights_fname)) {
                input_dir = cand;
                break;
            }
        }
        if (input_dir.IsNull()) input_dir = candidate_dirs.front();
    }
    config.input_data_dir = input_dir;
    config.data_file = Form("data_merged_%s.root", tbin_name.Data());
    config.simulated_file = Form("reconmc_merged_%s.root", tbin_name.Data());
    config.generated_file = Form("genmc_merged_%s.root", tbin_name.Data());
    config.weights_file = weights_fname;
    config.force_rebin = force_rebin;
    config.weight_species = "Acc";
    config.weight_name = "weight";

    config.bin_variables = {"Mpi0eta"};
    config.n_bins = {n_bins};
    config.bin_min = {m_min};
    config.bin_max = {m_max};
    config.luminosity_file = Form("%s/data/flux_GlueXI_GlueX2020.root", repo_root.Data());

    cout << "==========================================================" << endl;
    cout << " Calculating Acceptance for " << tbin_name << " (maxL=" << maxL << ")" << endl;
    cout << " Fit Result Directory: " << config.fit_result_dir << endl;
    cout << " Result File:          " << config.result_file_name << endl;
    cout << " Input Data Directory: " << config.input_data_dir << endl;
    cout << " Weights File:         " << config.weights_file << endl;
    cout << " Luminosity File:      " << config.luminosity_file << endl;
    cout << "==========================================================" << endl;

    CalculateCrossSection(config);
    SaveAcceptance(config);
}

void CalculateAcceptance(TString source_dir, TString output_file,
                         TString mass_variable, TString t_variable) {
    struct AcceptanceRow {
        Double_t mass;
        Double_t mass_width;
        Double_t t_dist;
        Double_t t_dist_width;
        Double_t acceptance;
    };

    std::vector<AcceptanceRow> rows;
    TSystemDirectory source("acceptance_source", source_dir);
    std::unique_ptr<TList> entries(source.GetListOfFiles());
    if (!entries) {
        std::cerr << "Error: Cannot list acceptance source directory: " << source_dir << std::endl;
        return;
    }

    TIter next(entries.get());
    while (auto* entry = dynamic_cast<TSystemFile*>(next())) {
        TString name = entry->GetName();
        if (!entry->IsDirectory() || name == "." || name == ".." ||
            !name.BeginsWith(mass_variable)) continue;

        TString result_path = Form("%s/%s/ResultsCrossSection.root", source_dir.Data(), name.Data());
        if (gSystem->AccessPathName(result_path)) {
            std::cerr << "Error: Missing per-bin acceptance file: " << result_path << std::endl;
            return;
        }
        std::unique_ptr<TFile> result_file(TFile::Open(result_path, "READ"));
        if (!result_file || result_file->IsZombie()) {
            std::cerr << "Error: Cannot read per-bin acceptance file: "
                      << result_path << std::endl;
            return;
        }

        auto* tree = result_file->Get<TTree>("CrossSection");
        if (!tree || tree->GetEntries() == 0) {
            std::cerr << "Error: Missing or empty CrossSection tree in "
                      << result_path << std::endl;
            return;
        }

        const TString mass_center_branch = mass_variable + "_center";
        const TString mass_width_branch = mass_variable + "_width";
        const TString t_center_branch = t_variable + "_center";
        const TString t_width_branch = t_variable + "_width";
        const TString required_branches[] = {
            mass_center_branch, mass_width_branch, t_center_branch, t_width_branch, "Acceptance"
        };
        for (const auto& branch : required_branches) {
            if (!tree->GetBranch(branch.Data())) {
                std::cerr << "Error: Required branch '" << branch << "' is missing from "
                          << result_path << std::endl;
                return;
            }
        }

        AcceptanceRow row{};
        tree->SetBranchAddress(mass_center_branch.Data(), &row.mass);
        tree->SetBranchAddress(mass_width_branch.Data(), &row.mass_width);
        tree->SetBranchAddress(t_center_branch.Data(), &row.t_dist);
        tree->SetBranchAddress(t_width_branch.Data(), &row.t_dist_width);
        tree->SetBranchAddress("Acceptance", &row.acceptance);
        tree->GetEntry(0);
        if (!std::isfinite(row.mass) || !std::isfinite(row.t_dist) ||
            !std::isfinite(row.acceptance) || row.acceptance <= 0.0) {
            std::cerr << "Error: Invalid acceptance metadata in " << result_path << std::endl;
            return;
        }
        rows.push_back(row);
    }

    if (rows.empty()) {
        std::cerr << "Error: No per-bin acceptance values found under " << source_dir << std::endl;
        return;
    }

    std::sort(rows.begin(), rows.end(), [](const AcceptanceRow& lhs, const AcceptanceRow& rhs) {
        if (lhs.t_dist != rhs.t_dist) return lhs.t_dist < rhs.t_dist;
        return lhs.mass < rhs.mass;
    });

    std::unique_ptr<TFile> output(TFile::Open(output_file, "RECREATE"));
    if (!output || output->IsZombie()) {
        std::cerr << "Error: Cannot create acceptance output file: " << output_file << std::endl;
        return;
    }

    TTree acceptance("acceptance", "Acceptance by mass and t bin");
    AcceptanceRow row{};
    acceptance.Branch("mass", &row.mass, "mass/D");
    acceptance.Branch("mass_width", &row.mass_width, "mass_width/D");
    acceptance.Branch("t", &row.t_dist, "t/D");
    acceptance.Branch("t_width", &row.t_dist_width, "t_width/D");
    acceptance.Branch("acceptance", &row.acceptance, "acceptance/D");
    for (const auto& value : rows) {
        row = value;
        acceptance.Fill();
    }
    if (acceptance.Write() <= 0) {
        std::cerr << "Error: Failed to write acceptance tree to " << output_file << std::endl;
        return;
    }
    output->Close();
    std::cout << "Saved " << rows.size() << " mass-t acceptance values to " << output_file << std::endl;
}
