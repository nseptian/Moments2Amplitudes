#pragma once

#if __has_include("TMath.h")
#include "TMath.h"
#else
#include <cmath>
namespace TMath {
    inline double Sqrt(double x) { return std::sqrt(x); }
}
#endif
#include <cmath>
#include <complex>
#include <vector>
#include <functional>
#include <string>

using namespace std;

namespace m2pw{

  class MassDependentFunction{
    public:
        using CustomFormulaFunc = std::function<complex<double>(double mass, const vector<double>& params)>;

        MassDependentFunction() = default;
        MassDependentFunction(const MassDependentFunction&) = default;
        MassDependentFunction(MassDependentFunction&&) = default;
        MassDependentFunction& operator=(const MassDependentFunction&) = default;
        MassDependentFunction& operator=(MassDependentFunction&&) = default;
        ~MassDependentFunction() = default;

        MassDependentFunction(int NMassBins, double FirstMassBinCenter, double MassBinWidth, int FuncType, int PolyOrder = 2, int L = 2) : 
            _NMassBins(NMassBins),
            _FirstMassBinCenter(FirstMassBinCenter),
            _MassBinWidth(MassBinWidth),
            _FuncType(FuncType),
            _PolyOrder(PolyOrder),
            _L(L) {}

        // Canonical PDG particle masses (GeV/c^2) and default lineshape constants
        static constexpr double kMassEta = 0.547853;
        static constexpr double kMassPi0 = 0.1349768;
        static constexpr double kMassKPlus = 0.493677;
        static constexpr double kMassEtaPrime = 0.95778;
        static constexpr double kDefaultBarrierRadius = 5.0677;          // ~1 fm in GeV^-1
        static constexpr double kDefaultFlatteRatioKK = 1.05;            // (g_KK/g_etapi)^2 from CBAR
        static constexpr double kDefaultFlatteRatioEtaPrimePi = 0.772;   // (g_etaprimepi/g_etapi)^2 from CBAR

        void SetCustomFormula(CustomFormulaFunc func, const string& formulaStr = "", int nParams = 0,
                              double phaseSpaceMass1 = kMassEta, double phaseSpaceMass2 = kMassPi0) {
            _customFormula = func;
            _formulaString = formulaStr;
            _nCustomParams = nParams;
            _phaseSpaceMass1 = phaseSpaceMass1;
            _phaseSpaceMass2 = phaseSpaceMass2;
            _isCustom = true;
        }

        bool HasCustomFormula() const { return _isCustom && (_customFormula != nullptr); }
        const string& GetFormulaString() const { return _formulaString; }
        void SetFormulaString(const string& str) { _formulaString = str; }
        void SetNCustomParams(int n) { _nCustomParams = n; }
        int GetL() const { return _L; }
        void SetL(int l) { _L = l; }
        bool HasCompassBkg() const { return _hasCompassBkg; }
        void SetCompassBkg(bool enabled) { _hasCompassBkg = enabled; }
        void SetPhaseSpaceMasses(double m1, double m2) { _phaseSpaceMass1 = m1; _phaseSpaceMass2 = m2; }

        static double PhaseSpaceFactor(double mass, double m1, double m2) {
            double s = mass * mass;
            double threshold_sq = (m1 + m2) * (m1 + m2);
            if (s <= threshold_sq) return 0.0;
            double diff_sq = (m1 - m2) * (m1 - m2);
            double k = TMath::Sqrt((s - threshold_sq) * (s - diff_sq)) / (2.0 * mass);
            return 2.0 * k / mass;
        }

        static double CompassBackgroundShape(double mass, double b, double c0, double m1, double m2) {
            const double m_thr = m1 + m2;
            if (mass <= m_thr || m_thr <= 0.0) return 0.0;
            const double s = mass * mass;
            const double m_diff = m1 - m2;
            const double q_sq = (s - m_thr * m_thr) * (s - m_diff * m_diff) / (4.0 * s);
            const double ratio = (mass - m_thr) / m_thr;
            const double shape = std::pow(ratio, b) * std::exp(-c0 * q_sq);
            return std::isfinite(shape) ? shape : 0.0;
        }

        static complex<double> GetCompassBackgroundAmplitude(
            double mass, double re, double im, double b, double c0, double m1, double m2) {
            const double shape = CompassBackgroundShape(mass, b, c0, m1, m2);
            return complex<double>(re * shape, im * shape);
        }

        static double BreakupMomentum(double mass, double m1, double m2) {
            double s = mass * mass;
            double threshold_sq = (m1 + m2) * (m1 + m2);
            if (s <= threshold_sq) return 0.0;
            double diff_sq = (m1 - m2) * (m1 - m2);
            return TMath::Sqrt((s - threshold_sq) * (s - diff_sq)) / (2.0 * mass);
        }

        static double BlattWeisskopfBarrierSq(int L, double q, double R = kDefaultBarrierRadius) {
            if (q <= 0.0) return (L == 0) ? 1.0 : 0.0;
            double z = (q * R) * (q * R);
            switch (L) {
                case 0:
                    return 1.0;
                case 1:
                    return (2.0 * z) / (1.0 + z);
                case 2:
                    return (13.0 * z * z) / (z * z + 3.0 * z + 9.0);
                case 3:
                    return (277.0 * z * z * z) / (z * z * z + 6.0 * z * z + 45.0 * z + 225.0);
                case 4: {
                    double z2 = z * z;
                    double z3 = z2 * z;
                    double z4 = z2 * z2;
                    return (12746.0 * z4) / (z4 + 10.0 * z3 + 135.0 * z2 + 1575.0 * z + 11025.0);
                }
                default:
                    return 1.0;
            }
        }

        static double BlattWeisskopfBarrier(int L, double q, double R = kDefaultBarrierRadius) {
            double bSq = BlattWeisskopfBarrierSq(L, q, R);
            return (bSq > 0.0) ? TMath::Sqrt(bSq) : 0.0;
        }

        static double DynamicBreitWignerWidth(double mass, double M0, double width0, int L, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            if (mass <= (m1 + m2) || M0 <= (m1 + m2)) return 0.0;
            double q = BreakupMomentum(mass, m1, m2);
            double q0 = BreakupMomentum(M0, m1, m2);
            if (q0 <= 0.0) return 0.0;
            double bSq = BlattWeisskopfBarrierSq(L, q, R);
            double b0Sq = BlattWeisskopfBarrierSq(L, q0, R);
            if (b0Sq <= 0.0) return 0.0;
            return width0 * (M0 / mass) * (q / q0) * (bSq / b0Sq);
        }

        static double BlattWeisskopfBarrierRatio(double mass, double M0, int L, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            if (mass <= (m1 + m2) || M0 <= (m1 + m2)) return 0.0;
            double q = BreakupMomentum(mass, m1, m2);
            double q0 = BreakupMomentum(M0, m1, m2);
            if (q0 <= 0.0) return 0.0;
            double bSq = BlattWeisskopfBarrierSq(L, q, R);
            double b0Sq = BlattWeisskopfBarrierSq(L, q0, R);
            if (b0Sq <= 0.0) return 0.0;
            return TMath::Sqrt(bSq / b0Sq);
        }

        static complex<double> EvaluateBarrierBreitWigner(double mass, double k, double M0, double width0, int L,
                                                        double m1, double m2, double R,
                                                        bool useDynamicWidth, bool peakNormalize) {
            if (mass <= (m1 + m2) || M0 <= (m1 + m2) || width0 <= 0.0) return complex<double>(0.0, 0.0);
            double bRatio = BlattWeisskopfBarrierRatio(mass, M0, L, m1, m2, R);
            double gamma = useDynamicWidth ? DynamicBreitWignerWidth(mass, M0, width0, L, m1, m2, R) : width0;
            double numerScale = peakNormalize ? (M0 * width0) : 1.0;
            double s = mass * mass;
            complex<double> denom(M0 * M0 - s, -M0 * gamma);
            return (k * numerScale * bRatio) / denom;
        }

        static complex<double> BarrierBreitWigner(double mass, double k, double M0, double width0, int L = 2, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            return EvaluateBarrierBreitWigner(mass, k, M0, width0, L, m1, m2, R, true, false);
        }

        static complex<double> PeakNormalizedBarrierBreitWigner(double mass, double k, double M0, double width0, int L = 2, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            return EvaluateBarrierBreitWigner(mass, k, M0, width0, L, m1, m2, R, true, true);
        }

        static complex<double> ConstantWidthBarrierBreitWigner(double mass, double k, double M0, double width0, int L = 2, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            return EvaluateBarrierBreitWigner(mass, k, M0, width0, L, m1, m2, R, false, false);
        }

        static complex<double> PeakNormalizedConstantWidthBarrierBreitWigner(double mass, double k, double M0, double width0, int L = 2, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            return EvaluateBarrierBreitWigner(mass, k, M0, width0, L, m1, m2, R, false, true);
        }

        static complex<double> BreitWigner(double mass, double k, double M0, double width0) {
            double s = mass * mass;
            complex<double> denom(M0 * M0 - s, -M0 * width0);
            return k / denom;
        }

        static complex<double> PeakNormalizedBreitWigner(double mass, double k, double M0, double width0) {
            double s = mass * mass;
            complex<double> denom(M0 * M0 - s, -M0 * width0);
            return (k * M0 * width0) / denom;
        }

        static complex<double> Flatte(double mass, double k, double M0, double g_etapi, double g_KK = -1.0, double g_etaprimepi = 0.0) {
            double g_etapi_sqr = g_etapi * g_etapi;
            double g_KK_sqr = g_KK * g_KK;
            double g_etaprimepi_sqr = g_etaprimepi * g_etaprimepi;
            if (g_KK < 0.0) {
                g_KK_sqr = g_etapi_sqr * kDefaultFlatteRatioKK;
            }
            if (g_etaprimepi < 0.0) {
                g_etaprimepi_sqr = g_etapi_sqr * kDefaultFlatteRatioEtaPrimePi;
            }

            double s = mass * mass;
            double rho_etapi = PhaseSpaceFactor(mass, kMassEta, kMassPi0);
            double rho_KK = PhaseSpaceFactor(mass, kMassKPlus, kMassKPlus);
            double rho_etaprimepi = PhaseSpaceFactor(mass, kMassEtaPrime, kMassPi0);

            complex<double> denominator(M0 * M0 - s, -(g_etapi_sqr * rho_etapi + g_KK_sqr * rho_KK + g_etaprimepi_sqr * rho_etaprimepi));
            return k / denominator;
        }

        static complex<double> BarrierTwoBreitWigner(double mass, double k1, double M1, double w1, double phase1,
                                                     double k2, double M2, double w2, double phase2,
                                                     int L = 2, double m1 = kMassEta, double m2 = kMassPi0, double R = kDefaultBarrierRadius) {
            complex<double> amp1 = BarrierBreitWigner(mass, k1, M1, w1, L, m1, m2, R) * exp(complex<double>(0.0, phase1));
            complex<double> amp2 = BarrierBreitWigner(mass, k2, M2, w2, L, m1, m2, R) * exp(complex<double>(0.0, phase2));
            return amp1 + amp2;
        }

        // Single parameter version
        double GetPWMagnitude(double mass, const double params) const {
            return GetPWMagnitude(mass, vector<double>{params}, false);
        }

        double GetPWPhase(double mass, const double params) const {
            return GetPWPhase(mass, vector<double>{params}, false);
        }

        // Vector parameter version (main implementation)
        complex<double> GetAmplitude(double mass, const vector<double>& params, bool include_globalphase = false) const {
            return ComputeAmplitude(mass, params, include_globalphase);
        }

        double GetPWMagnitude(double mass, const vector<double>& params, bool include_globalphase = false) const {
            complex<double> amp = GetAmplitude(mass, params, include_globalphase);
            return abs(amp);
        }

        double GetPWPhase(double mass, const vector<double>& params, bool include_globalphase = false) const {
            complex<double> amp = GetAmplitude(mass, params, include_globalphase);
            return arg(amp);
        }

        int GetNMassBins() const { return _NMassBins; }
        double GetFirstMassBinCenter() const { return _FirstMassBinCenter; }
        double GetMassBinWidth() const { return _MassBinWidth; }
        int GetFuncType() const { return _FuncType; }
        int GetPolyOrder() const { return _PolyOrder; }
        
        // Get number of parameters needed for this function type
        // If _PolyOrder == -1 the polynomial block is disabled and contributes 0 parameters.
        int GetNParameters() const {
            int polyBlock = 0;
            if (_PolyOrder >= 0) {
                // polynomial block layout: m_threshold, m_expansion, then 2*(order+1) real/imag coefficients
                polyBlock = 2 + 2*(_PolyOrder + 1);
            }
            const int compassBkgBlock = _hasCompassBkg ? 4 : 0;
            const int bkgBlock = polyBlock + compassBkgBlock;
            if (_isCustom && _nCustomParams > 0) {
                return _nCustomParams + bkgBlock;
            }
            int base = 0;
            switch (_FuncType) {
                case 0: // Polynomial (pure conformal polynomial)
                    base = 0;
                    break;
                case 1: // Flatté + polynomial
                    base = 5; // k,  Mass, g_etapi, g_KK, g_etaprimepi
                    break;
                case 2: // Breit-Wigner + polynomial
                    base = 3; // k, M, width
                    break;
                case 3: // Two Breit-Wigner + polynomial
                    base = 6; // k1, M1, width1, k2, M2, width2
                    break;
                case 4: // Flatte + Breit-Wigner + polynomial
                    base = 8; // k_fl, g_etapi, g_KK, g_etaprimepi, M_fl, k_bw, M_bw, width_bw
                    break;
                case 5: // Custom formula
                    return _nCustomParams + bkgBlock;
                case 6: // Barrier Breit-Wigner + background
                    base = 3;
                    break;
                case 7: // Two Barrier Breit-Wigner + background
                    base = 6;
                    break;
            }

            if (_FuncType == 0) {
                return bkgBlock; // pure polynomial / background function
            }

            return base + bkgBlock;
        }

    private:
        int _NMassBins = 0;
        double _FirstMassBinCenter = 0.0;
        double _MassBinWidth = 0.0;
        int _FuncType = 0;
        int _PolyOrder = 2;  // Polynomial order for conformal polynomial
        int _L = 2;          // Wave orbital angular momentum for barrier factors
        bool _isCustom = false;
        bool _hasCompassBkg = false;
        int _nCustomParams = 0;
        double _phaseSpaceMass1 = 0.547853;
        double _phaseSpaceMass2 = 0.1349768;
        string _formulaString = "";
        CustomFormulaFunc _customFormula = nullptr;

        bool HasPhaseSpacePrefactor(const string& rhoName) const {
            string compactFormula;
            compactFormula.reserve(_formulaString.size());
            for (char c : _formulaString) {
                if (c != ' ' && c != '\t' && c != '\n' && c != '\r') {
                    compactFormula += c;
                }
            }
            return compactFormula.find("sqrt(" + rhoName + ")") != string::npos;
        }

        bool HasPhaseSpacePrefactor() const {
            return HasPhaseSpacePrefactor("rho_etapi") || HasPhaseSpacePrefactor("rho_system");
        }

        double GetPhaseSpacePrefactor(double mass) const {
            if (HasPhaseSpacePrefactor("rho_system")) {
                return std::sqrt(PhaseSpaceFactor(mass, _phaseSpaceMass1, _phaseSpaceMass2));
            }
            if (HasPhaseSpacePrefactor("rho_etapi")) {
                return std::sqrt(PhaseSpaceFactor(mass, kMassEta, kMassPi0));
            }
            return 1.0;
        }

        // Core amplitude calculation
        complex<double> ComputeAmplitude(double mass, const vector<double>& params, bool include_globalphase) const {
            if (params.empty()) {
                return complex<double>(0.0, 0.0);
            }

            // Check mass bin bounds
            int bin = static_cast<int>((mass - _FirstMassBinCenter) / _MassBinWidth);
            if (bin < 0 || bin >= _NMassBins) {
                return complex<double>(0.0, 0.0);
            }

            if (_isCustom && _customFormula) {
                if (_PolyOrder < 0 && !_hasCompassBkg) {
                    return _customFormula(mass, params);
                }

                // Wave has a custom formula lineshape plus optional conformal polynomial and/or COMPASS NR background
                int baseReq = 0;
                int nPhases = 0;
                if (_FuncType == 1) { // Flatte
                    baseReq = 5;
                    nPhases = (include_globalphase && params.size() > 1) ? 1 : 0;
                } else if (_FuncType == 2 || _FuncType == 6) { // Breit-Wigner
                    baseReq = 3;
                    nPhases = (include_globalphase && params.size() > 1) ? 1 : 0;
                } else if (_FuncType == 3 || _FuncType == 7) { // Two Breit-Wigner
                    baseReq = 6;
                    nPhases = (include_globalphase && params.size() > 2) ? 2 : 0;
                } else if (_FuncType == 4) { // Flatte + BW
                    baseReq = 8;
                    nPhases = (include_globalphase && params.size() > 2) ? 2 : 0;
                } else if (_FuncType == 5) { // Generic CustomFormula (e.g. K-matrix / P-vector)
                    nPhases = (include_globalphase && params.size() > 1) ? 1 : 0;
                    const int polyBlockSizeTmp = (_PolyOrder >= 0) ? (2 + 2 * (_PolyOrder + 1)) : 0;
                    const int compassBkgTmp = _hasCompassBkg ? 4 : 0;
                    const int tailSize = polyBlockSizeTmp + compassBkgTmp + nPhases;
                    if (static_cast<int>(params.size()) > tailSize) {
                        baseReq = static_cast<int>(params.size()) - tailSize;
                    }
                }

                const int polyBlockSize = (_PolyOrder >= 0) ? (2 + 2 * (_PolyOrder + 1)) : 0;
                const int compassBkgBlockSize = _hasCompassBkg ? 4 : 0;
                const int totalBkgSize = polyBlockSize + compassBkgBlockSize;
                if (baseReq > 0 && static_cast<int>(params.size()) >= baseReq + totalBkgSize + nPhases) {
                    std::vector<double> baseWithPhase(params.begin(), params.begin() + baseReq);
                    if (nPhases > 0) {
                        baseWithPhase.insert(baseWithPhase.end(), params.end() - nPhases, params.end());
                    }
                    std::complex<double> totalAmp = _customFormula(mass, baseWithPhase);

                    int offset = baseReq;
                    if (polyBlockSize > 0) {
                        double m_threshold = params[offset];
                        double m_expansion = params[offset + 1];
                        std::vector<double> polyParams(params.begin() + offset + 2, params.begin() + offset + polyBlockSize);
                        std::complex<double> polyAmp = GetConformalPolynomialAmplitude(mass, polyParams, m_threshold, m_expansion);
                        if (HasPhaseSpacePrefactor()) {
                            polyAmp *= GetPhaseSpacePrefactor(mass);
                        }
                        totalAmp += polyAmp;
                        offset += polyBlockSize;
                    }
                    if (compassBkgBlockSize > 0) {
                        std::complex<double> compassBkgAmp = GetCompassBackgroundAmplitude(
                            mass, params[offset], params[offset + 1], params[offset + 2], params[offset + 3],
                            _phaseSpaceMass1, _phaseSpaceMass2);
                        if (HasPhaseSpacePrefactor()) {
                            compassBkgAmp *= GetPhaseSpacePrefactor(mass);
                        }
                        totalAmp += compassBkgAmp;
                    }

                    return totalAmp;
                } else {
                    return _customFormula(mass, params);
                }
            }

            vector<double> coreParams = params;
            double phase = 0.0;
            double phase_flatte = 0.0;
            double phase_bw = 0.0;
            double phase1 = 0.0;
            double phase2 = 0.0;
            if (include_globalphase && params.size() > 1) {
                if (_FuncType == 4 && params.size() > 2) {
                    // case-4 uses two independent phases appended in order: [phase_flatte, phase_bw]
                    phase_bw = coreParams.back();
                    coreParams.pop_back();
                    phase_flatte = coreParams.back();
                    coreParams.pop_back();
                } else if ((_FuncType == 3 || _FuncType == 7) && params.size() > 2) {
                    // case-3 and case-7 use two independent phases appended in order: [phase1, phase2]
                    phase2 = coreParams.back();
                    coreParams.pop_back();
                    phase1 = coreParams.back();
                    coreParams.pop_back();
                } else {
                    phase = coreParams.back();
                    coreParams.pop_back();
                }
            }

            if (coreParams.empty()) {
                return complex<double>(0.0, 0.0);
            }
            // Determine whether polynomial and/or COMPASS NR background blocks are present.
            const bool hasPoly = (_PolyOrder >= 0);
            const int polyBlockSize = hasPoly ? (2 + 2*(_PolyOrder + 1)) : 0; // threshold, expansion, coeffs
            const int compassBkgBlockSize = _hasCompassBkg ? 4 : 0; // bkg_re, bkg_im, bkg_b, bkg_c0
            auto evalBackgrounds = [&](size_t baseReq) -> complex<double> {
                complex<double> bkgAmp(0.0, 0.0);
                size_t offset = baseReq;
                if (hasPoly && coreParams.size() >= offset + static_cast<size_t>(polyBlockSize)) {
                    double m_threshold = coreParams[offset];
                    double m_expansion = coreParams[offset + 1];
                    vector<double> polyParams(coreParams.begin() + offset + 2, coreParams.begin() + offset + polyBlockSize);
                    bkgAmp += GetConformalPolynomialAmplitude(mass, polyParams, m_threshold, m_expansion);
                    offset += static_cast<size_t>(polyBlockSize);
                }
                if (_hasCompassBkg && coreParams.size() >= offset + static_cast<size_t>(compassBkgBlockSize)) {
                    bkgAmp += GetCompassBackgroundAmplitude(
                        mass, coreParams[offset], coreParams[offset + 1], coreParams[offset + 2], coreParams[offset + 3],
                        _phaseSpaceMass1, _phaseSpaceMass2);
                }
                return bkgAmp;
            };

            // cout << "Computing amplitude for mass = " << mass << ", funcType = " << _FuncType 
            //      << ", hasPoly = " << hasPoly << ", polyOrder = " << _PolyOrder 
            //      << ", total params = " << params.size() << ", coreParams = " << coreParams.size() << endl;

            switch (_FuncType) {
                case 0:  // Polynomial (pure conformal polynomial)
                    {
                        // Pure polynomial function: expect [m_threshold, m_expansion, coeffs...]
                        if (coreParams.size() < 4) {
                            return complex<double>(0.0, 0.0);
                        }
                        const double m_threshold = coreParams[0];
                        const double m_expansion = coreParams[1];
                        vector<double> polyParams(coreParams.begin() + 2, coreParams.end());
                        return GetConformalPolynomialAmplitude(mass, polyParams, m_threshold, m_expansion) * exp(complex<double>(0, phase));
                    }

                case 1: // Flatté + optional polynomial
                    {
                        // Flatté base layout without polynomial: [k, Mass, g_etapi, g_KK, g_etaprimepi]
                        const int baseReq = 5; // k + tail (Mass,g_etapi,g_KK,g_etaprimepi)
                        // cout << "FuncType 1: baseReq = " << baseReq << ", coreParams size = " << coreParams.size() << endl;

                        if (coreParams.size() < static_cast<size_t>(baseReq)) return complex<double>(0.0, 0.0);

                        double k = coreParams[0];
                        vector<double> flatteParams(coreParams.begin(), coreParams.begin() + baseReq);
                        // cout << "Flatte params: ";
                        // for (size_t i = 0; i < flatteParams.size(); ++i) {
                        //     cout << flatteParams[i] << " ";
                        // }
                        // cout << endl;
                        complex<double> flatteAmp = GetFlatteAmplitude(mass, k, flatteParams) * exp(complex<double>(0, phase));
                        return flatteAmp + evalBackgrounds(static_cast<size_t>(baseReq));
                    }

                case 2:  // Breit-Wigner + optional polynomial
                    {
                        // Base BW expects [k, M, width] then optional poly block appended
                        // cout << "FuncType 2: baseReq = " << 3 << ", coreParams size = " << coreParams.size() << endl;

                        const int baseReq = 3;
                        if (coreParams.size() < static_cast<size_t>(baseReq)) return complex<double>(0.0, 0.0);
                        double k = coreParams[0];
                        vector<double> bwParams(coreParams.begin(), coreParams.begin() + baseReq);
                        complex<double> bwAmp = GetBreitWignerAmplitude(mass, k, bwParams) * exp(complex<double>(0, phase));
                        return bwAmp + evalBackgrounds(static_cast<size_t>(baseReq));
                    }

                case 3: // Coherent sum of two Breit-Wigners + optional polynomial
                    {
                        if (coreParams.size() < 6) {
                            return complex<double>(0.0, 0.0);
                        }

                        const double k1 = coreParams[0];
                        const double M1 = coreParams[1];
                        const double w1 = coreParams[2];

                        const double k2 = coreParams[3];
                        const double M2 = coreParams[4];
                        const double w2 = coreParams[5];

                        const double s = mass * mass;
                        const complex<double> denom1(M1 * M1 - s, -M1 * w1);
                        const complex<double> denom2(M2 * M2 - s, -M2 * w2);

                        // If single phase was passed (backward compatibility):
                        if (phase1 == 0.0 && phase != 0.0) {
                            phase2 = phase;
                        }

                        // resonance 1 rotated by phase1, resonance 2 rotated by phase2
                        complex<double> amp_1 = (k1 / denom1) * exp(complex<double>(0, phase1));
                        complex<double> amp_2 = (k2 / denom2) * exp(complex<double>(0, phase2));
                        complex<double> baseAmp = amp_1 + amp_2;
                        return baseAmp + evalBackgrounds(6);
                    }

                case 4: // Coherent sum of Flatté + Breit-Wigner + optional polynomial
                    {
                        // Flatté part expects [k_fl, MassFlatte, g_etapi, g_KK, g_etaprimepi], BW part expects [k_bw, MassBW, WidthBW], then optional poly block appended
                        const int flatteReq = 5;
                        const int bwReq = 3;
                        if (coreParams.size() < static_cast<size_t>(flatteReq + bwReq)) return complex<double>(0.0, 0.0);

                        double k_fl = coreParams[0];
                        vector<double> flatteParams(coreParams.begin(), coreParams.begin() + flatteReq);
                        complex<double> flatteAmp = GetFlatteAmplitude(mass, k_fl, flatteParams) * exp(complex<double>(0, phase_flatte));

                        double k_bw = coreParams[flatteReq];
                        vector<double> bwParams(coreParams.begin() + flatteReq, coreParams.begin() + flatteReq + bwReq);
                        complex<double> bwAmp = GetBreitWignerAmplitude(mass, k_bw, bwParams) * exp(complex<double>(0, phase_bw));

                        complex<double> baseAmp = flatteAmp + bwAmp;
                        return baseAmp + evalBackgrounds(static_cast<size_t>(flatteReq + bwReq));
                    }

                case 6: // Relativistic Blatt-Weisskopf Breit-Wigner + optional polynomial
                    {
                        const int baseReq = 3;
                        if (coreParams.size() < static_cast<size_t>(baseReq)) return complex<double>(0.0, 0.0);
                        double k = coreParams[0];
                        double M = coreParams[1];
                        double width = coreParams[2];
                        complex<double> bwAmp = BarrierBreitWigner(mass, k, M, width, _L) * exp(complex<double>(0, phase));
                        return bwAmp + evalBackgrounds(static_cast<size_t>(baseReq));
                    }

                case 7: // Coherent sum of two Blatt-Weisskopf Breit-Wigners + optional polynomial
                    {
                        if (coreParams.size() < 6) return complex<double>(0.0, 0.0);
                        const double k1 = coreParams[0];
                        const double M1 = coreParams[1];
                        const double w1 = coreParams[2];
                        const double k2 = coreParams[3];
                        const double M2 = coreParams[4];
                        const double w2 = coreParams[5];

                        if (phase1 == 0.0 && phase != 0.0) {
                            phase2 = phase;
                        }

                        complex<double> amp_1 = BarrierBreitWigner(mass, k1, M1, w1, _L) * exp(complex<double>(0, phase1));
                        complex<double> amp_2 = BarrierBreitWigner(mass, k2, M2, w2, _L) * exp(complex<double>(0, phase2));
                        complex<double> baseAmp = amp_1 + amp_2;
                        return baseAmp + evalBackgrounds(6);
                    }
                    
                default:
                    return complex<double>(0.0, 0.0);
            }
        }

        // Unified Breit-Wigner calculation
        complex<double> GetBreitWignerAmplitude(double mass, double k, const vector<double>& params) const {
            // Require explicit mass and width from parameters.
            if (params.size() < 3) {
                return complex<double>(0.0, 0.0);
            }

            return BreitWigner(mass, k, params[1], params[2]);
        }

        // Flatté amplitude for case 1 & case 4
        complex<double> GetFlatteAmplitude(double mass, double k, const vector<double>& params) const {
            if (params.size() < 5) {
                return complex<double>(0.0, 0.0);
            }

            return Flatte(mass, k, params[1], params[2], params[3], params[4]);
        }
        
        // Phase space factor: ρ = 2k/√s
        double GetPhaseSpaceFactor(double mass, double m1, double m2) const {
            double s = mass * mass;
            double threshold_sq = (m1 + m2) * (m1 + m2);
            
            if (s <= threshold_sq) return 0.0;
            
            // Breakup momentum: k = √[(s-(m₁+m₂)²)(s-(m₁-m₂)²)]/(2√s)
            double diff_sq = (m1 - m2) * (m1 - m2);
            double k = TMath::Sqrt((s - threshold_sq) * (s - diff_sq)) / (2.0 * mass);
            
            return 2.0 * k / mass;
        }

        // Polynomial amplitude (conformal mapping basis)
        complex<double> GetConformalPolynomialAmplitude(
            double mass,
            const vector<double>& params,
            double thresholdMass,
            double expansionMass) const {
            // Parameters structure:
            // params[0] = re_0 (real part of z^0 coefficient)
            // params[1] = im_0 (imag part of z^0 coefficient)
            // params[2] = re_1 (real part of z^1 coefficient)
            // params[3] = im_1 (imag part of z^1 coefficient)
            // ... and so on for higher orders
            
            // Default conformal parameters
            double m_threshold = thresholdMass;  // threshold mass (η + π⁰)
            double s_min = m_threshold * m_threshold;  // threshold in s
            double m_expansion = expansionMass;   // expansion point mass
            double s_0 = m_expansion * m_expansion;    // expansion point in s
            
            // Compute canonical conformal variable z using threshold-shifted sqrt(s - s_min)
            double s = mass * mass;
            double sqrt_s_minus_smin = 0.0;
            if (s > s_min) {
                sqrt_s_minus_smin = TMath::Sqrt(s - s_min);
            }
            double sqrt_s0_minus_smin = 0.0;
            if (s_0 > s_min) {
                sqrt_s0_minus_smin = TMath::Sqrt(s_0 - s_min);
            }
            const double denom = sqrt_s_minus_smin + sqrt_s0_minus_smin;
            double z = 0.0;
            if (std::abs(denom) > 1e-12) {
                z = (sqrt_s_minus_smin - sqrt_s0_minus_smin) / denom;
            }
            
            // Build polynomial: sum_{i=0}^{N} (re_i + i*im_i) * z^i
            complex<double> amplitude(0.0, 0.0);
            
            if (params.size() < 2) {
                // Minimum: need at least re_0 and im_0
                return complex<double>(0.0, 0.0);
            }
            
            // Determine polynomial order from number of parameters
            // params layout: [re_0, im_0, re_1, im_1, re_2, im_2, ...]
            // For order N, we need 2*(N+1) parameters
            int order = params.size() / 2 - 1;
            
            double z_power = 1.0;
            for (int i = 0; i <= order; ++i) {
                size_t re_idx = 2*i;      // index for re_i
                size_t im_idx = 2*i + 1;  // index for im_i
                
                if (re_idx < params.size() && im_idx < params.size()) {
                    complex<double> coeff(params[re_idx], params[im_idx]);
                    amplitude += coeff * z_power;
                    z_power *= z;
                }
            }
            
            return amplitude;
        }

        // Complex phase space factor with analytic continuation below threshold
        complex<double> GetComplexPhaseSpaceFactor(double mass, double m1, double m2) const {
            double s = mass * mass;
            double threshold = m1 + m2;
            double threshold_sq = threshold * threshold;
            
            if (s >= threshold_sq) {
                // Above threshold: real and positive
                double diff_sq = (m1 - m2) * (m1 - m2);
                double k = TMath::Sqrt((s - threshold_sq) * (s - diff_sq)) / (2.0 * mass);
                double rho = 2.0 * k / mass;
                return complex<double>(rho, 0.0);
            } else {
                // Below threshold: imaginary (analytic continuation)
                double diff_sq = (m1 - m2) * (m1 - m2);
                double k_sq = (threshold_sq - s) * (s - diff_sq) / (4.0 * s);
                
                if (k_sq > 0) {
                    double k = TMath::Sqrt(k_sq);
                    double rho = 2.0 * k / mass;
                    return complex<double>(0.0, rho);  // Pure imaginary
                } else {
                    return complex<double>(0.0, 0.0);
                }
            }
        }
  };
}