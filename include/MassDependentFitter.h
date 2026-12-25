#pragma once

#include "ParameterHelper.h"
#include "MomentHelper.h"
#include "MassDependentMoments.h"
#include "Equation.h"
#include "Setup.h"
#include <TString.h>
#include <Fit/Fitter.h>
#include "MassDependentFunction.h"
#include <TObjString.h>
#include <TFile.h>
#include <TTree.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <vector>
#include <map>
#include <set>
#include <memory>
#include <string>
#include <TRandom3.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <TStopwatch.h>

namespace m2pw {

    using equation_t = std::vector<Equation>;
    using HS::FIT::Setup;

    class MassDependentFitter {
    public:
        /**
         * @brief Configuration for mass dependence of different l values
         */
        struct MassDependenceConfig {
            enum class ModelType {
                Polynomial = 0,
                FlattePlusPolynomial = 1,
                BreitWignerPlusPolynomial = 2,
                TwoBreitWignerPlusPolynomial = 3,
                FlatteBreitWignerPlusPolynomial = 4,
                CustomFormula = 5,
                BarrierBreitWignerPlusPolynomial = 6,
                TwoBarrierBreitWignerPlusPolynomial = 7
            };

            struct WaveModelConfig {
                TString waveName;
                ModelType modelType = ModelType::BreitWignerPlusPolynomial;
                int polyOrder = 2;
                TString formula = "";                           // Explicit formula expression
                std::vector<TString> parameterNames = {};       // List of parameter names
                bool hasCompassBkg = false;                       // Append COMPASS NR background [bkg_re, bkg_im, bkg_b, bkg_c0]

                WaveModelConfig() = default;
                WaveModelConfig(const TString& name, ModelType type, int order = 2, const TString& form = "", const std::vector<TString>& params = {})
                    : waveName(name), modelType(type), polyOrder(order), formula(form), parameterNames(params) {}
            };

            std::map<int, std::vector<WaveModelConfig>> massDependentWaves;  // ELL -> list of wave model configs
            std::vector<int> massIndependentL;                       // ELL values that are mass independent
            
            // Constructor with default behavior
            MassDependenceConfig() {
                massDependentWaves[2] = {{"a2_1320", ModelType::BreitWignerPlusPolynomial}};  // Default: only ELL=2 with single wave
                massIndependentL = {0, 1};            // ELL=0,1 mass independent
            }
            
            // Check if a given ELL value is mass dependent
            bool IsMassDependent(int ell) const {
                return massDependentWaves.find(ell) != massDependentWaves.end();
            }
            
            // Check if a given ELL value is mass independent
            bool IsMassIndependent(int ell) const {
                return std::find(massIndependentL.begin(), massIndependentL.end(), ell) != massIndependentL.end();
            }
            
            // Get wave names for a given ELL value
            std::vector<TString> GetWaves(int ell) const {
                auto it = massDependentWaves.find(ell);
                if (it == massDependentWaves.end()) {
                    return {};
                }

                std::vector<TString> waveNames;
                waveNames.reserve(it->second.size());
                for (const auto& waveConfig : it->second) {
                    waveNames.push_back(waveConfig.waveName);
                }
                return waveNames;
            }

            const std::vector<WaveModelConfig>* GetWaveModel(int ell) const {
                auto it = massDependentWaves.find(ell);
                if (it == massDependentWaves.end()) {
                    return nullptr;
                }

                return &it->second;
            }
        };

        /**
         * @brief Configuration for selecting which H moments to include in chi2
         */
        struct MomentsConfig {
            std::vector<int> includedL;     // L values of moments to include in chi2
            std::vector<int> excludedL;     // L values of moments to exclude from chi2
            bool includeAll;                // If true, include all moments (ignore other settings)
            
            // Constructor with default behavior (include all)
            MomentsConfig() : includeAll(true) {}
            
            // Constructor to include specific L values
            MomentsConfig(const std::vector<int>& included) 
                : includedL(included), includeAll(false) {}
            
            // Check if a given L value should be included in chi2
            bool ShouldIncludeL(int L) const {
                if (includeAll) return true;
                
                // Check exclusion list first
                if (std::find(excludedL.begin(), excludedL.end(), L) != excludedL.end()) {
                    return false;
                }
                
                // If inclusion list is empty, include all except excluded
                if (includedL.empty()) return true;
                
                // Check inclusion list
                return std::find(includedL.begin(), includedL.end(), L) != includedL.end();
            }
        };

        // Parameter mapping utilities
        struct ParameterInfo {
            TString name;
            TString refl_str;
            TString l_str;
            TString m_str;
            TString base_name;
            int ell_value = -1;
            bool isPhase = false;
            
            ParameterInfo() = default;
            ParameterInfo(const TString& parName);
        };

        struct ParameterEvalPlan {
            TString par_name;
            TString base_name;
            int ell_value = -1;
            bool isPhase = false;
            bool isMassDependent = false;
            bool isSharedResonance = false;
        };
        
        // Constructor with both mass dependence and moments configuration
        MassDependentFitter(const Setup& setup, 
                                   std::vector<double> mass_bins, 
                                   double l_max, 
                                   double noise, 
                                   std::vector<TString> noUse,
                                   const MassDependenceConfig& massDepConfig,
                                   const MomentsConfig& hMomentsConfig);
        
        ~MassDependentFitter() = default;

        unsigned int NDim() const;
        
        /**
         * @brief Evaluate chi2 with current parameter values
         * @return Current chi2 value
         */
        double EvalChi2() const;
        
        /**
         * @brief Print which moments are included in chi2 calculation
         */
        void PrintIncludedMoments() const;

        /**
         * @brief Print covariance matrices for every mass bin
         * @param printInverse If true, prints the inverse covariance matrix (W = V^-1) instead of V
         */
        void PrintCovarianceMatrices(bool printInverse = false) const;

        /**
         * @brief Print covariance matrix for a specific mass bin
         * @param massBin Mass bin center in GeV
         * @param printInverse If true, prints the inverse covariance matrix (W = V^-1) instead of V
         */
        void PrintCovarianceMatrix(double massBin, bool printInverse = false) const;

        void PrintEquations(const TString opt = "", const double mass_bin_center = 0.0) const;
        void SetEquationValues(MassDependentMoments& moms);
        void SetEquationValuesFromMCMCEntry(const MassDependentMoments& moms, Long64_t entryIndex);
        void PrintParNameIndices() const;
        void PrintParCurrentVals(double mass_bin_center) const;     

        double DoEval(const std::map<TString, std::vector<double>>& massDepPars, 
                     const std::map<TString, std::map<TString, std::vector<double>>>& massIndepPars);
        
        // Getters
        const std::vector<double>& GetMassBins() const { return massBins_; }
        double GetLastChi2() const { return lastChi2_; }
        double GetLastMomentsChi2() const { return lastMomentsChi2_; }
        double GetLastConstraintPenalty() const { return lastConstraintPenalty_; }
        
        // Method to set/update configuration
        void SetMassDependenceConfig(const MassDependenceConfig& config);
        void SetWaveCustomFormula(int ell, const TString& waveName,
                                 std::function<std::complex<double>(double, const std::vector<double>&)> formula,
                                 const TString& formulaStr = "",
                                 double phaseSpaceMass1 = 0.547853,
                                 double phaseSpaceMass2 = 0.1349768);
        void SetMomentsConfig(const MomentsConfig& config);
        void SetMinimizerPrintLevel(int level);
        void SetMaxFunctionCalls(int maxCalls);
        void SetMinimizerStrategy(int strategy);
        void SetMinimizerTolerance(double tolerance);
        void SetMaxIterations(int maxIterations);
        
        // Parallel execution control
        void SetEnableParallelization(bool enable) { enableParallelization_ = enable; }
        bool GetEnableParallelization() const { return enableParallelization_; }
        void SetParallelDuringMinimization(bool enable) { parallelDuringMinimization_ = enable; }
        bool GetParallelDuringMinimization() const { return parallelDuringMinimization_; }
        
        // Covariance matrix control
        void SetUseCovarianceMatrix(bool use) { useCovarianceMatrix_ = use; }
        bool GetUseCovarianceMatrix() const { return useCovarianceMatrix_; }

        struct BinCovarianceCache {
            std::vector<size_t> eqnIndices;
            std::vector<TString> momentNames;
            TMatrixDSym covMatrix;
            TMatrixDSym invCovMatrix;
            mutable TVectorD deltaVec;
            bool isValid = false;

            BinCovarianceCache() = default;

            BinCovarianceCache(const BinCovarianceCache& other)
                : eqnIndices(other.eqnIndices), momentNames(other.momentNames), isValid(other.isValid) {
                if (other.covMatrix.GetNrows() > 0) {
                    covMatrix.ResizeTo(other.covMatrix.GetNrows(), other.covMatrix.GetNcols());
                    covMatrix = other.covMatrix;
                }
                if (other.invCovMatrix.GetNrows() > 0) {
                    invCovMatrix.ResizeTo(other.invCovMatrix.GetNrows(), other.invCovMatrix.GetNcols());
                    invCovMatrix = other.invCovMatrix;
                }
                if (other.deltaVec.GetNrows() > 0) {
                    deltaVec.ResizeTo(other.deltaVec.GetNrows());
                    deltaVec = other.deltaVec;
                }
            }

            BinCovarianceCache& operator=(const BinCovarianceCache& other) {
                if (this != &other) {
                    eqnIndices = other.eqnIndices;
                    momentNames = other.momentNames;
                    isValid = other.isValid;
                    if (other.covMatrix.GetNrows() > 0) {
                        covMatrix.ResizeTo(other.covMatrix.GetNrows(), other.covMatrix.GetNcols());
                        covMatrix = other.covMatrix;
                    } else {
                        covMatrix.Clear();
                    }
                    if (other.invCovMatrix.GetNrows() > 0) {
                        invCovMatrix.ResizeTo(other.invCovMatrix.GetNrows(), other.invCovMatrix.GetNcols());
                        invCovMatrix = other.invCovMatrix;
                    } else {
                        invCovMatrix.Clear();
                    }
                    if (other.deltaVec.GetNrows() > 0) {
                        deltaVec.ResizeTo(other.deltaVec.GetNrows());
                        deltaVec = other.deltaVec;
                    } else {
                        deltaVec.Clear();
                    }
                }
                return *this;
            }

            BinCovarianceCache(BinCovarianceCache&& other) noexcept
                : eqnIndices(std::move(other.eqnIndices)), momentNames(std::move(other.momentNames)), isValid(other.isValid) {
                if (other.covMatrix.GetNrows() > 0) {
                    covMatrix.ResizeTo(other.covMatrix.GetNrows(), other.covMatrix.GetNcols());
                    covMatrix = other.covMatrix;
                }
                if (other.invCovMatrix.GetNrows() > 0) {
                    invCovMatrix.ResizeTo(other.invCovMatrix.GetNrows(), other.invCovMatrix.GetNcols());
                    invCovMatrix = other.invCovMatrix;
                }
                if (other.deltaVec.GetNrows() > 0) {
                    deltaVec.ResizeTo(other.deltaVec.GetNrows());
                    deltaVec = other.deltaVec;
                }
            }

            BinCovarianceCache& operator=(BinCovarianceCache&& other) noexcept {
                if (this != &other) {
                    eqnIndices = std::move(other.eqnIndices);
                    momentNames = std::move(other.momentNames);
                    isValid = other.isValid;
                    if (other.covMatrix.GetNrows() > 0) {
                        covMatrix.ResizeTo(other.covMatrix.GetNrows(), other.covMatrix.GetNcols());
                        covMatrix = other.covMatrix;
                    } else {
                        covMatrix.Clear();
                    }
                    if (other.invCovMatrix.GetNrows() > 0) {
                        invCovMatrix.ResizeTo(other.invCovMatrix.GetNrows(), other.invCovMatrix.GetNcols());
                        invCovMatrix = other.invCovMatrix;
                    } else {
                        invCovMatrix.Clear();
                    }
                    if (other.deltaVec.GetNrows() > 0) {
                        deltaVec.ResizeTo(other.deltaVec.GetNrows());
                        deltaVec = other.deltaVec;
                    } else {
                        deltaVec.Clear();
                    }
                }
                return *this;
            }
        };
        
        void SetNumThreads(int nthreads);  // Implementation in .cpp
        int GetNumThreads() const { return numThreads_; }
        
        // Get current configuration
        const MassDependenceConfig& GetMassDependenceConfig() const { return massDependenceConfig_; }
        const MomentsConfig& GetMomentsConfig() const { return hMomentsConfig_; }
        int GetMinimizerPrintLevel() const { return minimizerPrintLevel_; }
        bool IsMinimizerValid() const { return minimizerIsValid_; }
        bool HasValidErrors() const { return minimizerHasValidErrors_; }
        bool HasMinimizerHitLimit() const { return minimizerHitLimit_; }
        const std::vector<TString>& GetLimitHitParameters() const { return limitHitParams_; }
        int GetMinimizerStatus() const { return minimizerStatus_; }
        void SetRejectBoundaryLimits(bool reject) { rejectBoundaryLimits_ = reject; }
        bool GetRejectBoundaryLimits() const { return rejectBoundaryLimits_; }
        void SetBoundaryLimitTolerance(double relTol) {
            if (relTol > 0.0) boundaryLimitRelTol_ = relTol;
        }
        double GetBoundaryLimitTolerance() const { return boundaryLimitRelTol_; }

        // Static factory methods for common configurations
        static MassDependenceConfig CreateDefaultConfig() {
            return MassDependenceConfig(); // ELL=2 mass dependent with a2_1320, ELL=0,1 mass independent
        }

        static MassDependenceConfig CreateDWaveTwoBreitWignerConfig() {
            MassDependenceConfig config;
            // Single D-wave model with two resonances: a2(1320) + a2(1700).
            config.massDependentWaves[2] = {{"a2_1320_1700", MassDependenceConfig::ModelType::TwoBreitWignerPlusPolynomial}};
            config.massIndependentL = {0, 1};
            return config;
        }
        
        static MassDependenceConfig CreateCustomConfig(const std::map<int, std::vector<MassDependenceConfig::WaveModelConfig>>& massDep,
                                                      const std::vector<int>& massIndep) {
            MassDependenceConfig config;
            config.massDependentWaves = massDep;
            config.massIndependentL = massIndep;
            return config;
        }

        // Static factory methods for H moment configurations
        static MomentsConfig CreateL4OnlyConfig() {
            return MomentsConfig({4});
        }
        
        static MomentsConfig CreateL2L4OnlyConfig() {
            return MomentsConfig({2, 4});
        }

        static MomentsConfig CreateL0L2L4OnlyConfig() {
            return MomentsConfig({0, 2, 4});
        }
        
        static MomentsConfig CreateIncludeAllConfig() {
            return MomentsConfig(); // Include all by default
        }

        /**
         * @brief Configuration for initial parameter value assignment and fixing per angular momentum L
         */
        struct WaveInitRule {
            enum class Strategy {
                Default,                          // S-wave: positive mag [0, 350], phase 0; P-wave: fixed 0; others: random
                FixedZero,                        // Fixed to 0.0
                FixedValue,                       // Fixed to fixedValue
                RandomPositiveMagnitudeZeroPhase, // Magnitudes ~ Uniform(minVal, maxVal), phases = fixedValue (default 0.0)
                RandomFullPhase,                 // Magnitudes ~ Uniform(minVal, maxVal), phases ~ Uniform(phaseMinVal, phaseMaxVal)
                FromFile                          // Loaded from result tree file
            };

            Strategy strategy = Strategy::Default;
            double minVal = 0.0;
            double maxVal = 350.0;
            double fixedValue = 0.0;
            bool isFixed = false;
            double phaseMinVal = -TMath::Pi();
            double phaseMaxVal = TMath::Pi();
            double relSpread = 0.0;   // Optional relative perturbation around file_path magnitudes
            double absFloor = 10.0;   // Minimum additive jitter floor when perturbing near-zero magnitudes
            double phaseSpread = 0.0; // Optional additive perturbation around file_path phases (unbounded)
            TString filePath = "";

            WaveInitRule() = default;
            WaveInitRule(Strategy strat,
                         double minV = 0.0,
                         double maxV = 350.0,
                         double fixedV = 0.0,
                         bool fix = false,
                         double phaseMin = -TMath::Pi(),
                         double phaseMax = TMath::Pi(),
                         double relSp = 0.0,
                         double absFl = 10.0,
                         double phaseSp = 0.0)
                : strategy(strat),
                  minVal(minV),
                  maxVal(maxV),
                  fixedValue(fixedV),
                  isFixed(fix),
                  phaseMinVal(phaseMin),
                  phaseMaxVal(phaseMax),
                  relSpread(relSp),
                  absFloor(absFl),
                  phaseSpread(phaseSp) {}
        };

        /**
         * @brief Random initialization controls for mass-dependent wave couplings and polynomials per L
         */
        struct MDInitRule {
            double couplingMin = -80.0;          // Covers fitted couplings up to |k| ~ 77 in S+P+D best fits
            double couplingMax = 80.0;
            double polyScale = 250.0;            // Calibrated conformal poly scale (~250 * 3.8^deg for best fits)
            double polyGrowth = 3.8;
            double fileRelSpread = 0.0;          // Relative perturbation around best-fit couplings loaded from file
            double fileCouplingFloor = 5.0;      // Minimum additive jitter floor for near-zero couplings
            double filePhaseSpread = 0.0;        // Additive perturbation around floating file phases (rad)
            bool randomizeLoadedCouplings = false; // Keep resonance shapes from file while randomizing couplings
            bool randomizeFloatingPhases = false;  // Draw unconstrained initial globalphase in [-pi, pi] when random
        };

        // Parameter management and minimization
        struct ParameterManager {
            std::vector<TString> parIndexNames;
            std::map<TString, double> parsList;
            std::vector<TString> fixedParNames;  // For fixed parameters
            std::map<TString, int> nameToIndex;
            std::map<TString, std::pair<double, double>> parameterLimits;  // Optional per-parameter limits
            std::map<TString, std::pair<double, double>> gaussianConstraints; // per-parameter gaussian constraint: mean,sigma
            std::vector<double> parErrors;  // Store parameter errors
            int totalNpars = 0;
            int randomSeed = -1;
            TRandom3 rng{0};
            MassDependentFitter& fitter;  // Reference to parent fitter

            // Per-L wave initialization rules (e.g. 0 -> S-wave, 1 -> P-wave)
            std::map<int, WaveInitRule> waveInitRules;
            std::map<int, MDInitRule> mdInitRules;
            std::set<TString> loadedFromFileParams;

            // Constructor
            ParameterManager(MassDependentFitter& f) : fitter(f) {}

            // Set wave initialization rules
            void SetWaveInitRule(int ell, const WaveInitRule& rule) { waveInitRules[ell] = rule; }
            void SetWaveInitRules(const std::map<int, WaveInitRule>& rules) { waveInitRules = rules; }
            void SetMDInitRule(int ell, const MDInitRule& rule) { mdInitRules[ell] = rule; }

            // Helper to resolve parameter name aliases (e.g. _g_s <-> _g_etapi)
            TString ResolveParName(const TString& parName) const {
                if (parsList.find(parName) != parsList.end()) return parName;
                if (parName.EndsWith("_g_s")) {
                    TString alt = parName;
                    alt.ReplaceAll("_g_s", "_g_etapi");
                    if (parsList.find(alt) != parsList.end()) return alt;
                } else if (parName.EndsWith("_g_etapi")) {
                    TString alt = parName;
                    alt.ReplaceAll("_g_etapi", "_g_s");
                    if (parsList.find(alt) != parsList.end()) return alt;
                }
                return parName;
            }

            // Accessor helpers
            bool HasParameter(const TString& parName) const {
                return parsList.find(ResolveParName(parName)) != parsList.end();
            }
            bool WasLoadedFromFile(const TString& parName) const {
                return loadedFromFileParams.find(ResolveParName(parName)) != loadedFromFileParams.end();
            }
            double GetValue(const TString& parName) const {
                auto it = parsList.find(ResolveParName(parName));
                if (it != parsList.end()) return it->second;
                return 0.0;
            }
            double GetError(const TString& parName) const {
                auto it = nameToIndex.find(ResolveParName(parName));
                if (it != nameToIndex.end() && it->second >= 0 && it->second < static_cast<int>(parErrors.size())) {
                    return parErrors[it->second];
                }
                return 0.0;
            }
            bool IsFixed(const TString& parName) const {
                TString res = ResolveParName(parName);
                return std::find(fixedParNames.begin(), fixedParNames.end(), res) != fixedParNames.end();
            }
            bool FixParameter(const TString& parName) {
                TString res = ResolveParName(parName);
                if (parsList.find(res) == parsList.end()) return false;
                if (!IsFixed(res)) fixedParNames.push_back(res);
                return true;
            }
            bool FreeParameter(const TString& parName) {
                TString res = ResolveParName(parName);
                auto it = std::find(fixedParNames.begin(), fixedParNames.end(), res);
                if (it != fixedParNames.end()) {
                    fixedParNames.erase(it);
                    return true;
                }
                return false;
            }

            // Add mass-independent parameters for selected L values with random initialization.
            void AddMassIndependentParameter(const std::vector<int>& targetELL,
                                            const int seed);

            // Add mass-independent parameters for selected L values initialized from a result tree,
            // with optional seed-based perturbation and fallback initialization for missing bins.
            void AddMassIndependentParameter(const std::vector<int>& targetELL,
                                            const TString filePath,
                                            const int seed = 0);

            // Add mass dependent parameters for specific waves with random initialization, options:
            // option = 0: add coupling + shared resonance mass/width parameters (default)
            // option = 1: option 0 + add shared global phase for all waves in the same L (e.g., "2+")
            // option = 2: option 0 + add shared global phase for all waves in the same L with the same reflectivity
            // option = 3: legacy alias of option 0
            void AddMassDependentParameter(const std::vector<int>& targetELL,
                                          const int seed,
                                          const int option);

            // Add mass dependent parameters for specific waves with initialization from result tree
            // (with optional seed-based perturbation around best fit and randomized missing fallback), options:
            // option = 0: add coupling + shared resonance mass/width parameters (default)
            // option = 1: option 0 + add shared global phase for all waves in the same L (e.g., "2+")
            // option = 2: option 0 + add shared global phase for all waves in the same L with the same reflectivity
            // option = 3: legacy alias of option 0
    
            void AddMassDependentParameter(const std::vector<int>& targetELL,
                                          const TString filePath,
                                          const int option,
                                          const int seed = 0);

            // Build list of parameter type names for a given function type/index
            std::vector<TString> BuildParamTypesForWave(int funcType, int funcIndex) const;

            bool SetParameterInitialValue(const TString& parName, double value);
            bool SetInitialValue(const TString& parName, double value, bool isFixed);
            bool SetParameterLimits(const TString& parName, double lower, double upper);
            void SetParameterInitialValues(const std::map<TString, double>& values);
            void SetParameterLimitsBatch(const std::map<TString, std::pair<double, double>>& limits);
            bool SetGaussianConstraint(const TString& parName, double mean, double sigma);

            // Return the registered parameter names in index order.
            const std::vector<TString>& GetParameterNames() const {
                return parIndexNames;
            }

            // Configure generalized Breit-Wigner reference values used when M/width are not supplied explicitly.
            bool ConfigureBreitWignerDefaultsForWave(const TString& waveName, double mass, double width);
            int ConfigureBreitWignerDefaults(int ellValue, double mass, double width);

            std::map<std::string, std::pair<double,double>> GetAmplitudeValuesAtMassBins(
                const std::vector<int>& targetELL,
                double massBinCenter);

            std::vector<double> GetValues() const;

            void PrintParameters() const;
            
            // Store results from minimizer including errors
            void StoreResults(const ROOT::Math::Minimizer* minimizer);

        };

        void MakeResultTree(const ParameterManager& paramManager, const TString& fileName) const;

        // Structures for fast precompiled parameter routing and evaluation
        enum class ParamRoutingSource {
            DirectMinuit,
            AmplitudeMagnitude,
            AmplitudePhase,
            ConstantValue
        };

        struct BinParamRouting {
            int varIdx = -1;
            ParamRoutingSource source = ParamRoutingSource::ConstantValue;
            int minuitIdx = -1;
            int ampIdx = -1;
            double constVal = 0.0;
        };

        struct PrecompiledWave {
            int funcIndex = -1;
            int funcType = -1;
            bool includeGlobalPhase = false;
            std::vector<int> minuitIndices;
        };

        struct PrecompiledAmplitude {
            TString baseName;
            int ellValue = -1;
            std::vector<PrecompiledWave> waves;
        };

        struct FastConstraint {
            int minuitIdx = -1;
            double mean = 0.0;
            double invSigmaSq = 0.0;
        };

        // Chi2 function class for minimization
        class Chi2Function {
        private:
            MassDependentFitter& fitter_;
            const std::vector<TString>& parIndexNames_;
            const ParameterManager* paramManager_ = nullptr;
            mutable std::map<TString, std::vector<double>> massDepPars_;
            mutable std::map<TString, std::map<TString, std::vector<double>>> massIndepPars_;
            mutable std::map<TString, double> currentValues_;

            // Precompiled execution plan
            bool precompiled_ = false;
            std::vector<FastConstraint> fastConstraints_;
            std::vector<PrecompiledAmplitude> amplitudes_;
            std::vector<std::vector<BinParamRouting>> binRouting_;
            mutable std::vector<std::vector<std::vector<double>>> preassembledWaveParams_;

        public:
            Chi2Function(MassDependentFitter& fitter, 
                        const std::vector<TString>& parIndexNames,
                        const ParameterManager& paramManager);

            double operator()(const double* mass_dep_pars) const;
            double EvalFast(const double* mass_dep_pars) const;
            bool IsPrecompiled() const { return precompiled_; }

        private:
            void BuildPrecompiledPlan();
            void MapParameters(const double* mass_dep_pars) const;
            void MapMassIndependentParameter(const TString& parName, double value) const;
            void MapMassDependentParameter(const TString& parName, double value) const;
        };

        // Utility methods
        static std::vector<TString> GetParNames();
        void MinimizeChi2(ParameterManager& paramManager);
        void FitMCMCTree(ParameterManager& paramManager, 
                         MassDependentMoments& moms, 
                         const TString& outputFileName,
                         Long64_t burnIn = 0, 
                         Long64_t maxEntries = -1, 
                         int stride = 1,
                         const TString& logDir = "");

private:
    std::map<double, ParameterHelper> pars_;
    std::map<double, equation_t> eqns_;
    std::map<double, equation_t> others_;
    std::vector<MassDependentFunction> massDepFuncs_;
    std::vector<double> massBins_;
    std::map<TString, int> parNameToIndex_;
    MassDependenceConfig massDependenceConfig_;
    MomentsConfig hMomentsConfig_;  // Configuration for moment selection
    std::map<TString, int> waveToFunctionIndex_;  // Maps wave names to function indices
    std::map<double, std::vector<int>> equationLCache_;  // Parsed L for each equation, per mass bin
    std::map<double, std::vector<ParameterInfo>> parameterInfoCache_;  // Parsed parameter metadata per mass bin
    std::map<double, std::vector<ParameterEvalPlan>> parameterEvalPlanCache_;  // Preclassified parameter evaluation plan per mass bin
    std::map<int, bool> massDependentEllCache_;  // Fast lookup for mass-dependent ell values
    std::map<int, std::vector<TString>> massDependentWaveNamesCache_;  // Fast lookup for wave names by ell

    // Caching for performance
    mutable double lastChi2_ = 0.0;
    mutable double lastMomentsChi2_ = 0.0;
    mutable double lastConstraintPenalty_ = 0.0;
    mutable std::vector<double> cachedParams_;
    mutable bool cacheValid_ = false;

    // Minimizer status and validity
    bool minimizerIsValid_ = false;
    bool minimizerHasValidErrors_ = false;
    bool minimizerHitLimit_ = false;
    std::vector<TString> limitHitParams_;
    bool rejectBoundaryLimits_ = true;
    double boundaryLimitRelTol_ = 1e-5;
    int minimizerStatus_ = -1;
    int minimizerPrintLevel_ = 0;
    int maxFunctionCalls_ = 1000000;
    int minimizerStrategy_ = 1;
    double minimizerTolerance_ = 1e-3;
    int maxIterations_ = 100000;
    
    // Parallel execution control
    bool enableParallelization_ = false;  // Disabled by default: sequential 14-bin evaluation is faster and deadlock-free
    int numThreads_ = 0;  // Number of threads (0 = auto policy, >0 = explicit count)
    bool parallelDuringMinimization_ = false;  // Default off: minimizer gradients are usually faster sequentially
    mutable bool inMinimization_ = false;  // Internal state flag for DoEval behavior

    // Covariance matrix evaluation
    bool useCovarianceMatrix_ = true;
    std::map<double, BinCovarianceCache> binCovarianceCache_;
    std::vector<BinCovarianceCache> binCovarianceCacheVec_;

    // Fast vector indexing for O(1) bin evaluations
    std::vector<equation_t*> eqnsVec_;
    std::vector<ParameterHelper*> parsVec_;
    std::vector<std::vector<int>> equationLCacheVec_;
    std::map<double, size_t> massBinToIndex_;

    // Helper methods
    void InitializeMassBins(const std::vector<double>& mass_bins);
    void InitializeMDFunctions();
    void BuildEquationLCache();
    void BuildParameterInfoCache();
    void BuildMassDependenceLookupCache();
    void BuildParameterEvalPlanCache();
    void BuildIndexVectors();

    bool IsMassDependentEll(int ell_value) const;
    const std::vector<TString>& GetMassDependentWaveNames(int ell_value) const;

    std::unique_ptr<ParameterInfo> ParseParameterName(const TString& parName) const;

    // Chi2 calculation
    double EvaluateChi2ForMassBin(size_t binIdx, ParameterHelper& pars) const;
    double EvaluateChi2ForMassBin(double massBin, ParameterHelper& pars) const;

    // Helper methods for amplitude-level evaluation (single or multiple waves)
    std::complex<double> GetCombinedAmplitude(double mass_bin,
                                              const TString& par_name,
                                              const std::map<TString, std::vector<double>>& massDepPars,
                                              int ell_value) const;

    // Helper method to map wave names to function indices
    int GetFunctionIndexForWave(const TString& waveName) const;

    // Helper method to extract L value from equation name (format: "H_alpha_L_M")
    int ExtractLFromEquationName(const TString& eqnName) const;

    // Helper method to determine if parameters for a given L are needed based on H moments config
    bool ParameterNeededForMoments(int ell_value, const MomentsConfig& hConfig) const;
    };

    // Implementation of inline methods
    inline MassDependentFitter::ParameterInfo::ParameterInfo(const TString& parName) {
        name = parName;
        std::unique_ptr<TObjArray> parts(parName.Tokenize("_"));
        if (parts->GetEntries() >= 3) {
            refl_str = ((TObjString*)parts->At(0))->GetString();
            l_str = ((TObjString*)parts->At(1))->GetString();
            m_str = ((TObjString*)parts->At(2))->GetString();
            ell_value = l_str.Atoi();
            isPhase = (refl_str == "aphi" || refl_str == "bphi");
        }

        base_name = name;
        base_name.ReplaceAll("phi", "");
    }
   
}