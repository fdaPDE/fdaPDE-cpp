#ifndef MY_FUN_H
#define MY_FUN_H

// Riferimenti nei commenti: "report" = srpde_hetero9_report (run_hetero9_srpde), "report hetero10" = srpde_hetero10_report
// (run_hetero10_srpde), "report Xu" = srpde_xu_report (run_hetero8_srpde)

#include <fdaPDE/fdapde.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace fdapde;
using matrix_t = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;
using vector_t = Eigen::Matrix<double, Eigen::Dynamic, 1>;
using sparse_matrix_t = Eigen::SparseMatrix<double>;
using fdapde::GridSearch;

enum class EdfTarget { Global, Points, Areal };


/********************************************* HELPER FUNCTIONS *********************************************/

template <typename D_matrixType, typename W_type, typename InvAType>
double edf(const D_matrixType& D_matrix, const W_type& W_, const sparse_matrix_t& Psi, int n_dofs,
           const InvAType& invA_, EdfTarget target = EdfTarget::Global, int n_points = 0, int r = 100, int seed = 109) {

    int n_locs = Psi.rows();
    matrix_t Us = matrix_t::Zero(n_locs, r);
    int seed_ = (seed == random_seed) ? std::random_device()() : seed;
    std::mt19937 rng(seed_);
    rademacher_distribution rademacher;

    int start_idx = 0;
    int end_idx = n_locs;

    if (target == EdfTarget::Points) {
        end_idx = n_points;
    } else if (target == EdfTarget::Areal) {
        start_idx = n_points;
    }

    for (int i = start_idx; i < end_idx; ++i) {
        for (int j = 0; j < r; ++j) {
            Us(i, j) = rademacher(rng);
        }
    }

    matrix_t Ys = Us.transpose() * Psi;
    matrix_t Bs = matrix_t::Zero(2 * n_dofs, r);
    Bs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W_ * Us;

    matrix_t x = invA_.solve(Bs);
    double trS = 0.0;
    for (int i = 0; i < r; ++i) {
        trS += Ys.row(i).dot(x.col(i).head(n_dofs));
    }
    return trS / r;
}

inline double ftPf(double lambda, const vector_t& g_, const sparse_matrix_t& R0_) {
    return lambda * g_.dot(R0_ * g_);
}

// Compute empirical variance for initialization 
inline double empirical_point_variance(const vector_t& values) {
    if (values.size() < 2) {
        throw std::invalid_argument(
            "At least two observations are required to compute a variance."
        );
    }

    const double mean = values.mean();
    const double ss = (values.array() - mean).square().sum();
    const double variance = ss / static_cast<double>(values.size() - 1);

    if (!std::isfinite(variance) || variance <= 0.0) {
        throw std::invalid_argument(
            "The empirical variance must be finite and strictly positive."
        );
    }

    return variance;
}
// Areal case. NOTE: since Var(Y_a) = sigma_a^2 / D_a, allora stimatore di sigma_a^2 = (1/(n-1)) * sum_i (Di_a*(Y_a_i - mean(Y_a))^2) 
inline double empirical_areal_variance(const vector_t& y_A, const sparse_matrix_t& D_matrix, unsigned int n_points) {
    const Eigen::Index n_A = y_A.size();

    if (n_A < 2) {
        throw std::invalid_argument(
            "At least two areal observations are required."
        );
    }

    if (D_matrix.rows() != D_matrix.cols() ||
        D_matrix.rows() < static_cast<Eigen::Index>(n_points) + n_A) {
        throw std::invalid_argument(
            "Incompatible dimensions for the areal variance initialization."
        );
    }

    double sum_weights = 0.0;
    double weighted_sum = 0.0;

    for (Eigen::Index i = 0; i < n_A; ++i) {
        const Eigen::Index idx =
            static_cast<Eigen::Index>(n_points) + i;

        const double d_i = D_matrix.coeff(idx, idx);

        if (!std::isfinite(d_i) || d_i <= 0.0) {
            throw std::invalid_argument(
                "Areal weights must be finite and strictly positive."
            );
        }

        sum_weights += d_i;
        weighted_sum += d_i * y_A(i);
    }

    const double weighted_mean = weighted_sum / sum_weights;

    double weighted_ss = 0.0;

    for (Eigen::Index i = 0; i < n_A; ++i) {
        const Eigen::Index idx =
            static_cast<Eigen::Index>(n_points) + i;

        const double d_i = D_matrix.coeff(idx, idx);
        const double residual = y_A(i) - weighted_mean;

        weighted_ss += d_i * residual * residual;
    }

    const double variance =
        weighted_ss / static_cast<double>(n_A - 1);

    if (!std::isfinite(variance) || variance <= 0.0) {
        throw std::invalid_argument(
            "The empirical areal variance scale must be finite and strictly positive."
        );
    }

    return variance;
}

inline sparse_matrix_t build_block_W(unsigned int n_points, unsigned int n_areal, double domain_area, double w_p, double w_a) {
    double scale = 1.0 / (static_cast<double>(n_points + n_areal) * domain_area); // normalizzazione per dimensione campionaria E area totale
    std::vector<Eigen::Triplet<double>> triplets_W;
    triplets_W.reserve(n_points + n_areal);
    for (unsigned int i = 0; i < n_points; ++i) {
        triplets_W.emplace_back(i, i, scale * w_p);
    }
    for (unsigned int i = 0; i < n_areal; ++i) {
        triplets_W.emplace_back(i + n_points, i + n_points, scale * w_a);
    }
    sparse_matrix_t W(n_points + n_areal, n_points + n_areal);
    W.setFromTriplets(triplets_W.begin(), triplets_W.end());
    return W;
}

inline std::vector<double> build_log10_seq(double exp_min, double exp_max, double step) {
    std::vector<double> seq;
    for (double xs = exp_min; xs <= exp_max + 1e-9; xs += step) {
        seq.push_back(std::pow(10.0, xs));
    }
    return seq;
}

inline void save_scalar(const std::string& filepath, double val) {
    std::ofstream f(filepath);
    if (!f.is_open()) throw std::runtime_error("save_scalar: cannot write " + filepath);
    f << std::setprecision(16) << val << "\n";
}

inline double read_scalar(const std::string& filepath) {
    double val = 0.0;
    std::ifstream f(filepath);
    if (!(f >> val)) throw std::runtime_error("read_scalar: cannot read a number from " + filepath);
    return val;
}

// Crea la cartella di output se manca: write_csv di fdaPDE, se la cartella non esiste, non scrive nulla e non avvisa
inline void ensure_dir(const std::string& dir) {
    std::filesystem::create_directories(dir);
}

// Calcola edf_i(lambda), somma delle 4 tracce (report Xu, eq. edf; Xu 2009, eq. 39):
// tr(N_lambda^{-1} N_i) + lambda * tr(C N_lambda^{-1} N_i)
// + lambda^2 * tr(C^2 N_lambda^{-1} N_i) + lambda^3 * tr(C^3 N_lambda^{-1} N_i)
// dove C = N_lambda^{-1} P, P = R1^T R0^{-1} R1 e N_i = Psi_i^T [WD]_ii Psi_i / (n|D|).
template <typename D_matrixType, typename W_type, typename InvAType>
double edf_xu_block(const D_matrixType& D_matrix, const W_type& W, const sparse_matrix_t& Psi,
                    const sparse_matrix_t& R1, int n_dofs, const InvAType& invA,
                    EdfTarget target, int n_points, int r = 100, int seed = 109) {

    int n_locs = Psi.rows();
    matrix_t Us = matrix_t::Zero(n_locs, r);
    int seed_ = (seed == random_seed) ? std::random_device()() : seed;
    std::mt19937 rng(seed_);
    rademacher_distribution rademacher;

    int start_idx = (target == EdfTarget::Areal) ? n_points : 0;
    int end_idx   = (target == EdfTarget::Points) ? n_points : n_locs;

    for (int i = start_idx; i < end_idx; ++i) {
        for (int j = 0; j < r; ++j) {
            Us(i, j) = rademacher(rng);
        }
    }

    matrix_t Ys = Us.transpose() * Psi; // r x n_dofs

    // Termine di ordine 0: F0 = N_lambda^{-1} Psi_i^T D_i W_i Us_i
    matrix_t Bs = matrix_t::Zero(2 * n_dofs, r);
    Bs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * Us;
    matrix_t F0 = invA.solve(Bs).topRows(n_dofs);

    // Per ogni matrice V, risolvere A_sp * [F_next; G_next] = [0; R1 * V]
    // restituisce esattamente F_next = (lambda * C) * V = lambda * N_lambda^{-1} R1^T R0^{-1} R1 * V.
    Bs.topRows(n_dofs).setZero();

    // Termine di ordine 1: F1 = (lambda * C) * F0
    Bs.bottomRows(n_dofs) = R1 * F0;
    matrix_t F1 = invA.solve(Bs).topRows(n_dofs);

    // Termine di ordine 2: F2 = (lambda * C)^2 * F0
    Bs.bottomRows(n_dofs) = R1 * F1;
    matrix_t F2 = invA.solve(Bs).topRows(n_dofs);

    // Termine di ordine 3: F3 = (lambda * C)^3 * F0
    Bs.bottomRows(n_dofs) = R1 * F2;
    matrix_t F3 = invA.solve(Bs).topRows(n_dofs);

    matrix_t F_tot = F0 + F1 + F2 + F3;

    double tr_sum = 0.0;
    for (int j = 0; j < r; ++j) {
        tr_sum += Ys.row(j).dot(F_tot.col(j));
    }
    return tr_sum / static_cast<double>(r);
}

// Errore se la fattorizzazione SparseLU non e' riuscita (per esempio matrice singolare a un lambda estremo): senza questo
// controllo i solve successivi restituirebbero risultati sbagliati senza alcun avviso
inline void check_factorization(const Eigen::SparseLU<sparse_matrix_t>& lu, const std::string& caller, double lambda) {
    if (lu.info() != Eigen::Success) {
        std::ostringstream msg;
        msg << caller << ": SparseLU factorization failed at lambda = " << lambda << " (" << lu.lastErrorMessage() << ")";
        throw std::runtime_error(msg.str());
    }
}

// GCV pesata V(lambda | rho) (report Xu, eq. gcv; Xu 2009, eq. 28a)
inline double compute_xu_weighted_gcv(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                      double domain_area, const sparse_matrix_t& D_matrix,
                                      const sparse_matrix_t& Psi, const sparse_matrix_t& R1,
                                      const sparse_matrix_t& R0, const vector_t& y, const vector_t& u,
                                      double lambda, double rho, unsigned int random_seed) {

    const unsigned int n = n_points + n_areal;
    sparse_matrix_t W = build_block_W(n_points, n_areal, domain_area, 1.0, rho);

    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "compute_xu_weighted_gcv", lambda);

    vector_t rhs = vector_t::Zero(2 * n_dofs);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;

    vector_t f = invA.solve(rhs).topRows(n_dofs);

    // Residui non corretti r = (I - S) y (Xu 2009, eq. 28c)
    vector_t r_vec = y - Psi * f;

    // Numeratore: r^T W D r, con W = diag(I, rho I) e D = diag(I, D_a)
    double r_W_r = 0.0;
    if (n_points > 0) {
        r_W_r += r_vec.head(n_points).squaredNorm();
    }
    if (n_areal > 0) {
        r_W_r += rho * (r_vec.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();
    }

    // tr S (Xu 2009, eq. 28b)
    double tr_H = edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Global, n_points, 100, random_seed);
    double tr_I_minus_H = static_cast<double>(n) - tr_H;

    if (tr_I_minus_H <= 1e-12) {
        return std::numeric_limits<double>::max();
    }

    // V(lambda | rho) = [(1/n) r^T W D r] / [(1/n) tr(I - S)]^2
    double num = r_W_r / static_cast<double>(n);
    double den = (tr_I_minus_H / static_cast<double>(n)) * (tr_I_minus_H / static_cast<double>(n));
    return num / den;
}

// GCV per supporto (report, eq. gcv): GCV(lambda | rho) = (1/n) [RSS_p / (1 - tr S_pp / n_p)^2 + RSS_a / (1 - tr S_aa / n_a)^2],
// con RSS_p = sum_i r_i^2 e RSS_a = sum_j |B_j| r_j^2. rho entra solo nel fit, cioe' in r e S
inline double compute_support_gcv(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                  double domain_area, const sparse_matrix_t& D_matrix,
                                  const sparse_matrix_t& Psi, const sparse_matrix_t& R1,
                                  const sparse_matrix_t& R0, const vector_t& y, const vector_t& u,
                                  double lambda, double rho, unsigned int random_seed_p, unsigned int random_seed_A) {

    const sparse_matrix_t W = build_block_W(n_points, n_areal, domain_area, 1.0, rho);

    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "compute_support_gcv", lambda);

    vector_t rhs = vector_t::Zero(2 * n_dofs);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;

    // Residui non corretti r = (I - S) y
    const vector_t r = y - Psi * invA.solve(rhs).topRows(n_dofs);
    const double RSS_p = r.head(n_points).squaredNorm();
    const double RSS_a = (r.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();

    // n_i - tr S_ii: il criterio e' definito solo se entrambi sono positivi
    const double dor_p = n_points - edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Points, n_points, 100, random_seed_p);
    const double dor_a = n_areal - edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Areal, n_points, 100, random_seed_A);
    if (dor_p <= 1e-12 || dor_a <= 1e-12) {
        std::cout << "  WARNING compute_support_gcv: GCV not defined at lambda = " << lambda << " (n_p - tr S_pp = " << dor_p
                  << ", n_a - tr S_aa = " << dor_a << ")" << std::endl;
        return std::numeric_limits<double>::max();
    }

    return (RSS_p / std::pow(dor_p / n_points, 2) + RSS_a / std::pow(dor_a / n_areal, 2)) / (n_points + n_areal);
}

// GCV del modello a effetti misti equivalente (report hetero10, eq. gcv): GCV(lambda | rho) = n ||W D r||^2 / [tr{W D (I - S)}]^2,
// con W = diag(I, rho I) e D = diag(I, D_a), cioe'
// n [sum_i r_i^2 + rho^2 sum_j |B_j|^2 r_j^2] / [n_p - tr S_pp + rho (sum_j |B_j| - tr(D_a S_aa))]^2
inline double compute_mixed_gcv(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                double domain_area, const sparse_matrix_t& D_matrix,
                                const sparse_matrix_t& Psi, const sparse_matrix_t& R1,
                                const sparse_matrix_t& R0, const vector_t& y, const vector_t& u,
                                double lambda, double rho, unsigned int random_seed_p, unsigned int random_seed_A) {

    const sparse_matrix_t W = build_block_W(n_points, n_areal, domain_area, 1.0, rho);

    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "compute_mixed_gcv", lambda);

    vector_t rhs = vector_t::Zero(2 * n_dofs);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;

    // ||W D r||^2, con i residui non corretti r = (I - S) y
    const vector_t D_r = D_matrix * (y - Psi * invA.solve(rhs).topRows(n_dofs));
    const double num = D_r.head(n_points).squaredNorm() + rho * rho * D_r.tail(n_areal).squaredNorm();

    // tr{W D (I - S)}: le tracce dei blocchi di D S si calcolano con edf, perche' D S = (D Psi) N_lambda^{-1} (D Psi)^T W
    const sparse_matrix_t D_Psi = D_matrix * Psi;
    sparse_matrix_t Id(n_points + n_areal, n_points + n_areal);
    Id.setIdentity();
    const double tr_DS_p = edf(Id, W, D_Psi, n_dofs, invA, EdfTarget::Points, n_points, 100, random_seed_p);
    const double tr_DS_a = edf(Id, W, D_Psi, n_dofs, invA, EdfTarget::Areal, n_points, 100, random_seed_A);
    const double den = n_points - tr_DS_p + rho * (D_matrix.diagonal().tail(n_areal).sum() - tr_DS_a);
    if (!(den > 0.0)) {
        std::cout << "  WARNING compute_mixed_gcv: GCV not defined at lambda = " << lambda << " (tr{WD(I - S)} = " << den << ")" << std::endl;
        return std::numeric_limits<double>::max();
    }

    return (n_points + n_areal) * num / (den * den);
}

// Errore se il forcing u non e' nullo: la correzione del bias dei residui (xu_variance_step) vale solo per u = 0
// (report Xu, Section 4.1)
inline void check_zero_forcing(const vector_t& u, const std::string& caller) {
    if ((u.array() != 0.0).any()) {
        throw std::invalid_argument(caller + ": the bias correction of the residuals is implemented only for a zero forcing term (u = 0).");
    }
}

// Errore se n_i - edf_i <= 0. Il valore esatto e' sempre >= 0 (report, Proposition 4; report Xu, Proposition 2)
// e vale 0 solo se il supporto i e' interpolato. Salvo arrotondamenti, la stima di Hutchinson di edf_i non supera n_i per
// i punti e per aree tutte uguali; con aree diverse puo' superarlo quando n_i - edf_i e' sotto l'errore Monte Carlo
inline void check_rdf(double rdf, const std::string& name, double lambda, double rho) {
    if (!(rdf > 0.0)) {
        std::ostringstream msg;
        msg << "xu_variance_step: " << name << " = " << rdf << " <= 0 at lambda = " << lambda << ", rho = " << rho
            << ". The exact value is >= 0: the data of this support are (almost) interpolated and the Hutchinson estimate"
            << " of the effective degrees of freedom is not reliable. Use a larger lambda or more probes.";
        throw std::runtime_error(msg.str());
    }
}

// Griglia fine di lambda centrata in lambda (in log10, semiampiezza half_window), troncata ai limiti della griglia lasca
inline std::vector<double> build_fine_seq(double lambda, const std::pair<double, double>& bounds, double half_window, double step) {
    double log10_center = std::log10(lambda);
    double exp_min = std::max(bounds.first,  log10_center - half_window);
    double exp_max = std::min(bounds.second, log10_center + half_window);
    return build_log10_seq(exp_min, exp_max, step);
}

// Avviso se lambda cade su un estremo della griglia lambda_seq: il minimo della GCV potrebbe stare fuori dalla griglia
inline void warn_lambda_at_edge(double lambda, const std::vector<double>& lambda_seq, const std::string& who) {
    const double log10_lambda = std::log10(lambda);
    if (log10_lambda <= std::log10(lambda_seq.front()) + 1e-9 || log10_lambda >= std::log10(lambda_seq.back()) - 1e-9) {
        std::cout << "  WARNING " << who << ": lambda = " << lambda << " is at the edge of the grid ["
                  << lambda_seq.front() << ", " << lambda_seq.back() << "]" << std::endl;
    }
}

/************************************************** STRUCTS **************************************************/

struct HeteroSRPDEResults {
    vector_t f;
    vector_t g;
    vector_t fitted;
    double sigma_sq_p = 0.0;
    double sigma_sq_A = 0.0;
    double edfs = 0.0;
    unsigned int n_iter = 0;
    std::vector<double> obj_history = {};
    std::vector<double> loss_p_history = {};
    std::vector<double> loss_A_history = {};
    std::vector<double> loss_global_history = {};
    std::vector<double> sigma_sq_p_history = {};
    std::vector<double> sigma_sq_A_history = {};
    double lambda_opt = 0.0;
    vector_t gcv_scores = {};
    std::vector<double> lambda_history = {};
    // Diagnostica del passo delle varianze di run_hetero8_srpde, run_hetero9_srpde e run_hetero10_srpde, una voce per iterazione (report Xu, Section 4)
    std::vector<double> rho_history = {};        // rho aggiornato
    std::vector<double> rss_bar_p_history = {};  // r_bar^(p)T r_bar^(p)
    std::vector<double> rss_bar_a_history = {};  // r_bar^(a)T D_a r_bar^(a)
    std::vector<double> edf_p_history = {};      // edf_p(lambda)
    std::vector<double> edf_a_history = {};      // edf_a(lambda)
    std::vector<double> rdf_p_history = {};      // n_p - edf_p(lambda)
    std::vector<double> rdf_a_history = {};      // n_a - edf_a(lambda)
};

struct NaiveSRPDEResults {
    vector_t f;
    vector_t g;
    vector_t fitted;
    double sigma_sq = 0.0;
    double edfs = 0.0;
};

struct ModelConfig {
    double domain_area = 1.0;
    unsigned int random_seed_p = 17;
    unsigned int random_seed_A = 23;
    unsigned int random_seed = 37;
    double tol = 1e-4;            // run_hetero8_srpde, run_hetero9_srpde e run_hetero10_srpde: tolleranza RELATIVA delta, max_i |sigma_i^2(k+1) - sigma_i^2(k)| / sigma_i^2(k) <= delta;
                                  // run_hetero_srpde: tolleranza assoluta sulla funzione obiettivo
    unsigned int max_iter = 50;
    bool verbose = false;
    bool init_with_residuals = false;
};

// Risultato del passo delle varianze a (lambda, rho) fissati (report Xu, Section 4)
struct XuVarianceStep {
    vector_t f;
    vector_t g;
    vector_t fitted;
    vector_t r;                   // residui non corretti, r = y - Psi f
    double rss_bar_p = 0.0;       // r_bar^(p)T r_bar^(p)
    double rss_bar_a = 0.0;       // r_bar^(a)T D_a r_bar^(a)
    double edf_p = 0.0;
    double edf_a = 0.0;
    double rdf_p = 0.0;           // n_p - edf_p
    double rdf_a = 0.0;           // n_a - edf_a
    double sigma_sq_p = 0.0;
    double sigma_sq_a = 0.0;
};

/****************************************** MODELS IMPLEMENTATION ******************************************/

// Hetero (v1): W = 1/(n * |Omega|) * diag(1, w_A), edf_p = tr(S_pp), edf_A = tr(S_aa)
HeteroSRPDEResults run_hetero_srpde(double init_wA, unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                    double domain_area, const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                    const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                    const vector_t& y, const vector_t& u, double lambda,
                                    unsigned int random_seed_p, unsigned int random_seed_A, unsigned int random_seed,
                                    const double tol_ = 1e-6, const unsigned int max_iter_ = 50, bool verbose = false) {

    double w_A = init_wA;
    double w_A_new = w_A;
    double sigma_sq_p = 0.0, sigma_sq_A = 0.0;
    vector_t f, g, fitted;
    double edf_p = 0.0, edf_A = 0.0, edfs = 0.0;

    double Jold = std::numeric_limits<double>::max(), Jnew = 0.0;
    unsigned int n_iter_ = 0;
    std::vector<double> obj_history, loss_p_history, loss_A_history, loss_global_history, sigma_sq_p_history, sigma_sq_A_history;

    while (n_iter_ < max_iter_ && std::abs(Jnew - Jold) > tol_) {
        w_A = w_A_new;
        sparse_matrix_t W = build_block_W(n_points, n_areal, domain_area, 1.0, w_A);

        SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
        Eigen::SparseLU<sparse_matrix_t> invA(A);
        check_factorization(invA, "run_hetero_srpde", lambda);

        vector_t rhs = vector_t::Zero(2 * n_dofs, 1);
        rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
        rhs.bottomRows(n_dofs) = u;

        vector_t x = invA.solve(rhs);
        f = x.topRows(n_dofs);
        g = x.bottomRows(n_dofs);
        fitted = Psi * f;

        edf_p = edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Points, n_points, 100, random_seed_p);
        edf_A = edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Areal, n_points, 100, random_seed_A);

        vector_t res = y - fitted;
        double Q_p = res.head(n_points).squaredNorm();
        double Q_a = (res.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();

        sigma_sq_p = Q_p / (n_points - edf_p);
        sigma_sq_A = Q_a / (n_areal - edf_A);
        w_A_new = sigma_sq_p / sigma_sq_A;

        double data_loss_p = Q_p;
        double data_loss_A = w_A * Q_a;
        double data_loss = (data_loss_p + data_loss_A) / ((n_points + n_areal) * domain_area);

        Jold = Jnew;
        Jnew = data_loss + ftPf(lambda, g, R0);
        n_iter_++;

        if (verbose) {
            std::cout << "Iter " << n_iter_ << " | diff: " << std::abs(Jnew - Jold) << std::endl;
        }

        obj_history.push_back(Jnew);
        loss_p_history.push_back(data_loss_p / (n_points * domain_area));
        loss_A_history.push_back(data_loss_A / (n_areal * domain_area));
        loss_global_history.push_back(data_loss);
        sigma_sq_p_history.push_back(sigma_sq_p);
        sigma_sq_A_history.push_back(sigma_sq_A);
    }

    edfs = edf_p + edf_A;
    return {f, g, fitted, sigma_sq_p, sigma_sq_A, edfs, n_iter_, obj_history,
            loss_p_history, loss_A_history, loss_global_history, sigma_sq_p_history, sigma_sq_A_history};
}

// Naive: W = 1/(n * |Omega|) * I
NaiveSRPDEResults run_naive_srpde(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                  double domain_area, const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                  const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                  const vector_t& y, const vector_t& u, double lambda,
                                  unsigned int random_seed, bool verbose = false) {

    sparse_matrix_t W = build_block_W(n_points, n_areal, domain_area, 1.0, 1.0);

    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "run_naive_srpde", lambda);

    vector_t rhs = vector_t::Zero(2 * n_dofs, 1);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;

    vector_t x = invA.solve(rhs);
    vector_t f = x.topRows(n_dofs);
    vector_t g = x.bottomRows(n_dofs);
    vector_t fitted = Psi * f;

    double edfs = edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Global, n_points, 100, random_seed);
    // Residui areali pesati con le aree (Var(y_j^(a)) = sigma^2 / |B_j|), come nel fit e in gcv_score
    vector_t res = y - fitted;
    double sigma_sq = (res.array().square() * D_matrix.diagonal().array()).sum() / (n_points + n_areal - edfs);

    return {f, g, fitted, sigma_sq, edfs};
}

/********************************************* DISPATCHER & GCV *********************************************/

inline HeteroSRPDEResults dispatch_model(const std::string& method,
                                         unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                         const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                         const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                         const vector_t& y, const vector_t& u, double lambda,
                                         const ModelConfig& cfg) {

    if (method == "hetero") {
        double init_sigma2p = 0.0;
        double init_sigma2A = 0.0;
        if (cfg.init_with_residuals) {
            sparse_matrix_t D_p = D_matrix.topLeftCorner(n_points, n_points);
            sparse_matrix_t Psi_p = Psi.topRows(n_points);
            vector_t y_p = y.head(n_points);
            auto res_p = run_naive_srpde(n_points, 0, n_dofs, cfg.domain_area, D_p, Psi_p, R1, R0, y_p, u, lambda, cfg.random_seed, cfg.verbose);
            vector_t residuals_p = y_p - res_p.fitted;

            sparse_matrix_t D_a = D_matrix.bottomRightCorner(n_areal, n_areal);
            sparse_matrix_t Psi_a = Psi.bottomRows(n_areal);
            vector_t y_a = y.tail(n_areal);
            auto res_a = run_naive_srpde(0, n_areal, n_dofs, cfg.domain_area, D_a, Psi_a, R1, R0, y_a, u, lambda, cfg.random_seed, cfg.verbose);
            vector_t residuals_a = y_a - res_a.fitted;

            init_sigma2p = empirical_point_variance(residuals_p);
            init_sigma2A = empirical_areal_variance(residuals_a, D_matrix, n_points);
        } else {
            init_sigma2p = empirical_point_variance(y.head(n_points));
            init_sigma2A = empirical_areal_variance(y.tail(n_areal), D_matrix, n_points);
        }
        double init_wA = init_sigma2p / init_sigma2A;
        return run_hetero_srpde(init_wA, n_points, n_areal, n_dofs, cfg.domain_area, D_matrix, Psi, R1, R0, y, u, lambda,
                                cfg.random_seed_p, cfg.random_seed_A, cfg.random_seed, cfg.tol, cfg.max_iter, cfg.verbose);
    } else if (method == "naive") {
        auto res = run_naive_srpde(n_points, n_areal, n_dofs, cfg.domain_area, D_matrix, Psi, R1, R0, y, u, lambda, cfg.random_seed, cfg.verbose);
        return {res.f, res.g, res.fitted, res.sigma_sq, res.sigma_sq, res.edfs, 1, {}, {}, {}, {}, {}, {}};
    } else if (method == "only_point") {
        sparse_matrix_t D_p = D_matrix.topLeftCorner(n_points, n_points);
        sparse_matrix_t Psi_p = Psi.topRows(n_points);
        vector_t y_p = y.head(n_points);
        auto res = run_naive_srpde(n_points, 0, n_dofs, cfg.domain_area, D_p, Psi_p, R1, R0, y_p, u, lambda, cfg.random_seed, cfg.verbose);
        return {res.f, res.g, res.fitted, res.sigma_sq, res.sigma_sq, res.edfs, 1, {}, {}, {}, {}, {}, {}};
    } else if (method == "only_area") {
        sparse_matrix_t D_a = D_matrix.bottomRightCorner(n_areal, n_areal);
        sparse_matrix_t Psi_a = Psi.bottomRows(n_areal);
        vector_t y_a = y.tail(n_areal);
        auto res = run_naive_srpde(0, n_areal, n_dofs, cfg.domain_area, D_a, Psi_a, R1, R0, y_a, u, lambda, cfg.random_seed, cfg.verbose);
        return {res.f, res.g, res.fitted, res.sigma_sq, res.sigma_sq, res.edfs, 1, {}, {}, {}, {}, {}, {}};
    }
    throw std::invalid_argument("Unknown method: " + method);
}

// GCV standard dei modelli a lambda fissato (hetero, naive, only_point, only_area): GCV(lambda) = n RSS / (n - edf)^2,
// con i residui areali pesati dalle aree (D) e, per hetero, da rho = sigma_p^2 / sigma_a^2
inline double gcv_score(const std::string& method,
                        unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                        const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                        const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                        const vector_t& y, const vector_t& u, double lambda,
                        const ModelConfig& cfg) {

    auto res = dispatch_model(method, n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, cfg);

    unsigned int n_active = n_points + n_areal;
    double rss = 0.0;

    if (method == "only_point") {
        n_active = n_points;
        rss = (res.fitted - y.head(n_points)).squaredNorm();
    } else if (method == "only_area") {
        n_active = n_areal;
        vector_t res_a = res.fitted - y.tail(n_areal);
        rss = (res_a.array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();
    } else if (method == "naive") {
        vector_t res_all = res.fitted - y;
        rss = (res_all.array().square() * D_matrix.diagonal().array()).sum();
    } else {
        vector_t res_all = res.fitted - y;
        double rss_p = res_all.head(n_points).squaredNorm();
        double rss_a = (res_all.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();
        double rho = res.sigma_sq_p / res.sigma_sq_A;
        rss = rss_p + rho * rss_a;
    }

    double n_obs = static_cast<double>(n_active);
    double dor = n_obs - res.edfs;
    return (n_obs / (dor * dor)) * rss;
}

/******************************** ITERATIVE GCV DI XU (2009): run_hetero8_srpde ********************************/

// Varianze iniziali (report Xu, Algorithm, step 0a): varianze empiriche dei dati oppure, con cfg.init_with_residuals,
// dei residui dei fit only_point e only_area con lambda scelto dalla GCV standard sulla griglia lasca
inline std::pair<double, double> xu_initial_variances(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                                      const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                                      const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                                      const vector_t& y, const vector_t& u,
                                                      const std::vector<double>& lasco_seq, const ModelConfig& cfg) {

    if (!cfg.init_with_residuals) {
        return {empirical_point_variance(y.head(n_points)),
                empirical_areal_variance(y.tail(n_areal), D_matrix, n_points)};
    }

    double best_gcv_p = std::numeric_limits<double>::max();
    double lambda_p_init = lasco_seq.front();
    for (double lam : lasco_seq) {
        double score_p = gcv_score("only_point", n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lam, cfg);
        if (score_p < best_gcv_p) {
            best_gcv_p = score_p;
            lambda_p_init = lam;
        }
    }
    auto res_p = dispatch_model("only_point", n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_p_init, cfg);

    double best_gcv_a = std::numeric_limits<double>::max();
    double lambda_a_init = lasco_seq.front();
    for (double lam : lasco_seq) {
        double score_a = gcv_score("only_area", n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lam, cfg);
        if (score_a < best_gcv_a) {
            best_gcv_a = score_a;
            lambda_a_init = lam;
        }
    }
    auto res_a = dispatch_model("only_area", n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_a_init, cfg);

    return {empirical_point_variance(y.head(n_points) - res_p.fitted),
            empirical_areal_variance(y.tail(n_areal) - res_a.fitted, D_matrix, n_points)};
}

// Passo delle varianze a (lambda, rho) fissati (report Xu, Section 4; Xu 2009, eq. 39):
// sigma_i^2 = r_bar^(i)T D_i r_bar^(i) / (n_i - edf_i(lambda)), con r_bar i residui corretti per il bias
inline XuVarianceStep xu_variance_step(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                       const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                       const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                       const vector_t& y, const vector_t& u,
                                       double lambda, double rho, const ModelConfig& cfg) {
    XuVarianceStep vs;

    // Fit del modello SRPDE pesato, con pesi W/(n|D|) e W = diag(I, rho I)
    sparse_matrix_t W = build_block_W(n_points, n_areal, cfg.domain_area, 1.0, rho);
    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "xu_variance_step", lambda);
    vector_t rhs = vector_t::Zero(2 * n_dofs);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;
    vector_t sol = invA.solve(rhs);
    vs.f = sol.topRows(n_dofs);
    vs.g = sol.bottomRows(n_dofs);
    vs.fitted = Psi * vs.f;
    vs.r = y - vs.fitted;

    // Residui corretti per il bias (report Xu, eq. biascorr): r_bar = r - lambda Psi C f. Il prodotto lambda C f si ottiene
    // risolvendo il sistema di sella con termine noto (0, R1 f) (report Xu, Remark "Computing products with lambda C"); vale per u = 0
    vector_t rhs_bias = vector_t::Zero(2 * n_dofs);
    rhs_bias.bottomRows(n_dofs) = R1 * vs.f;
    vector_t lambda_C_f = invA.solve(rhs_bias).topRows(n_dofs);
    vector_t r_bar = vs.r - Psi * lambda_C_f;

    vs.rss_bar_p = r_bar.head(n_points).squaredNorm();
    vs.rss_bar_a = (r_bar.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();

    // edf_i(lambda) con lo stimatore di Hutchinson (report Xu, eq. edf) e gradi di liberta' residui n_i - edf_i
    vs.edf_p = edf_xu_block(D_matrix, W, Psi, R1, n_dofs, invA, EdfTarget::Points, n_points, 100, cfg.random_seed_p);
    vs.edf_a = edf_xu_block(D_matrix, W, Psi, R1, n_dofs, invA, EdfTarget::Areal, n_points, 100, cfg.random_seed_A);
    vs.rdf_p = static_cast<double>(n_points) - vs.edf_p;
    vs.rdf_a = static_cast<double>(n_areal)  - vs.edf_a;

    vs.sigma_sq_p = vs.rss_bar_p / vs.rdf_p;
    vs.sigma_sq_a = vs.rss_bar_a / vs.rdf_a;
    return vs;
}

// Passo di smoothing a rho fissato (report Xu, eq. gcv; Xu 2009, eq. 28a): lambda = argmin V(lambda | rho) sulla griglia.
// Restituisce lambda e i punteggi GCV sulla griglia
inline std::pair<double, vector_t> xu_select_lambda(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                                    const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                                    const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                                    const vector_t& y, const vector_t& u,
                                                    const std::vector<double>& lambda_seq, double rho, const ModelConfig& cfg) {
    vector_t gcv_scores(lambda_seq.size());
    for (size_t idx = 0; idx < lambda_seq.size(); ++idx) {
        gcv_scores[idx] = compute_xu_weighted_gcv(n_points, n_areal, n_dofs, cfg.domain_area,
                                                  D_matrix, Psi, R1, R0, y, u,
                                                  lambda_seq[idx], rho, cfg.random_seed);
    }
    Eigen::Index min_idx = 0;
    gcv_scores.minCoeff(&min_idx);
    return {lambda_seq[min_idx], gcv_scores};
}

// Aggiunge a res le storie dell'iterazione corrente: funzione obiettivo e perdite a (lambda, rho), passo delle varianze vs
inline void push_iteration_history(HeteroSRPDEResults& res, const XuVarianceStep& vs, unsigned int n_points, unsigned int n_areal,
                                   const sparse_matrix_t& D_matrix, const sparse_matrix_t& R0,
                                   double lambda, double rho, const ModelConfig& cfg) {
    const double RSS_p = vs.r.head(n_points).squaredNorm();
    const double RSS_a = (vs.r.tail(n_areal).array().square() * D_matrix.diagonal().tail(n_areal).array()).sum();
    const double data_loss = (RSS_p + rho * RSS_a) / (static_cast<double>(n_points + n_areal) * cfg.domain_area);
    res.obj_history.push_back(data_loss + ftPf(lambda, vs.g, R0));
    res.loss_p_history.push_back(RSS_p / (static_cast<double>(n_points) * cfg.domain_area));
    res.loss_A_history.push_back((rho * RSS_a) / (static_cast<double>(n_areal) * cfg.domain_area));
    res.loss_global_history.push_back(data_loss);
    res.sigma_sq_p_history.push_back(vs.sigma_sq_p);
    res.sigma_sq_A_history.push_back(vs.sigma_sq_a);
    res.rho_history.push_back(vs.sigma_sq_p / vs.sigma_sq_a);
    res.rss_bar_p_history.push_back(vs.rss_bar_p);
    res.rss_bar_a_history.push_back(vs.rss_bar_a);
    res.edf_p_history.push_back(vs.edf_p);
    res.edf_a_history.push_back(vs.edf_a);
    res.rdf_p_history.push_back(vs.rdf_p);
    res.rdf_a_history.push_back(vs.rdf_a);
}

// Fit SRPDE pesato a (lambda, rho) fissati, con pesi W/(n|D|) e W = diag(I, rho I): scrive f, g, fitted ed edfs in res
inline void weighted_srpde_fit(HeteroSRPDEResults& res, unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                               const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                               const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                               const vector_t& y, const vector_t& u, double lambda, double rho, const ModelConfig& cfg) {
    sparse_matrix_t W = build_block_W(n_points, n_areal, cfg.domain_area, 1.0, rho);
    SparseBlockMatrix<double, 2, 2> A(-Psi.transpose() * D_matrix * W * Psi, lambda * R1.transpose(), R1, R0);
    Eigen::SparseLU<sparse_matrix_t> invA(A);
    check_factorization(invA, "weighted_srpde_fit", lambda);

    vector_t rhs = vector_t::Zero(2 * n_dofs);
    rhs.topRows(n_dofs) = -Psi.transpose() * D_matrix * W * y;
    rhs.bottomRows(n_dofs) = u;

    vector_t sol = invA.solve(rhs);
    res.f = sol.topRows(n_dofs);
    res.g = sol.bottomRows(n_dofs);
    res.fitted = Psi * res.f;
    res.edfs = edf(D_matrix, W, Psi, n_dofs, invA, EdfTarget::Global, n_points, 100, cfg.random_seed);
}

// Hetero (v8): iterative GCV (Xu, Geophys. J. Int., 2009, Section 3; report Xu, Section 5.2)
// lasco_bounds, lasco_step: griglia lasca di lambda (in log10) per l'inizializzazione
// fine_half_window, fine_step: griglia fine centrata nel lambda corrente (in log10)
// final_lambda_seq_out: ultima griglia di lambda usata, cioe' quella dei gcv_scores restituiti
// fixed_seq: se non vuota, griglia fissa di lambda usata in tutte le ricerche (inizializzazione e ogni iterazione)
//            al posto della griglia lasca e di quella fine mobile; i gcv_scores restituiti sono allora la GCV
//            a convergenza su tutta fixed_seq. La griglia lasca serve ancora per le varianze iniziali
HeteroSRPDEResults run_hetero8_srpde(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                     const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                     const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                     const vector_t& y, const vector_t& u,
                                     const std::pair<double, double>& lasco_bounds, double lasco_step,
                                     double fine_half_window, double fine_step,
                                     const ModelConfig& cfg,
                                     std::vector<double>& final_lambda_seq_out,
                                     const std::vector<double>& fixed_seq = {}) {

    check_zero_forcing(u, "run_hetero8_srpde");
    const std::vector<double> lasco_seq = build_log10_seq(lasco_bounds.first, lasco_bounds.second, lasco_step);
    const bool use_fixed_seq = !fixed_seq.empty();
    const std::vector<double>& init_seq = use_fixed_seq ? fixed_seq : lasco_seq;  // griglia della prima ricerca di lambda

    // STEP 0.1: varianze iniziali e rho iniziale
    double sigma_sq_p = 0.0;
    double sigma_sq_A = 0.0;
    std::tie(sigma_sq_p, sigma_sq_A) = xu_initial_variances(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lasco_seq, cfg);
    double rho = sigma_sq_p / sigma_sq_A;

    // STEP 0.2: lambda iniziale con la GCV pesata sulla griglia lasca (o su fixed_seq)
    double lambda = 0.0;
    vector_t gcv_scores;
    std::tie(lambda, gcv_scores) = xu_select_lambda(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, init_seq, rho, cfg);
    final_lambda_seq_out = init_seq;

    HeteroSRPDEResults res;
    bool converged = false;

    // CICLO ITERATIVO: STEP 1 (varianze a lambda fissato), STEP 2 (lambda a rho fissato, su griglia fine o fissa)
    while (res.n_iter < cfg.max_iter && !converged) {

        std::cout << "  ---Iteration #" << res.n_iter + 1 << "..." << std::endl;

        const double sigma_sq_p_old = sigma_sq_p;
        const double sigma_sq_A_old = sigma_sq_A;
        const double rho_old = rho;
        const double lambda_old = lambda;

        // ------STEP 1: passo delle varianze a (lambda, rho) correnti------
        const XuVarianceStep vs = xu_variance_step(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, rho, cfg);
        check_rdf(vs.rdf_p, "n_p - edf_p", lambda, rho);
        check_rdf(vs.rdf_a, "n_a - edf_a", lambda, rho);
        sigma_sq_p = vs.sigma_sq_p;
        sigma_sq_A = vs.sigma_sq_a;
        rho = sigma_sq_p / sigma_sq_A;

        // ------STEP 2: lambda con la GCV pesata su fixed_seq o su griglia fine centrata nel lambda corrente------
        final_lambda_seq_out = use_fixed_seq ? fixed_seq : build_fine_seq(lambda, lasco_bounds, fine_half_window, fine_step);
        std::tie(lambda, gcv_scores) = xu_select_lambda(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u,
                                                        final_lambda_seq_out, rho, cfg);

        // Storie per la diagnostica: funzione obiettivo e perdite a (lambda_old, rho_old), passo delle varianze
        push_iteration_history(res, vs, n_points, n_areal, D_matrix, R0, lambda_old, rho_old, cfg);
        res.lambda_history.push_back(lambda);

        res.n_iter++;

        // ------STEP 3: criterio di arresto, solo sulle varianze------
        // variazione relativa, indipendente dalle unita' di misura (sigma_a^2 ha le unita' di y^2 x area)
        const double rel_change_p = std::abs(sigma_sq_p - sigma_sq_p_old) / sigma_sq_p_old;
        const double rel_change_a = std::abs(sigma_sq_A - sigma_sq_A_old) / sigma_sq_A_old;
        converged = std::max(rel_change_p, rel_change_a) <= cfg.tol;
    }

    // Avvisi diagnostici: mancata convergenza e lambda sul bordo della griglia (dati di un supporto quasi interpolati se al bordo inferiore)
    if (!converged) {
        std::cout << "  WARNING run_hetero8_srpde: no convergence in " << cfg.max_iter << " iterations (relative tolerance "
                  << cfg.tol << ")" << std::endl;
    }
    warn_lambda_at_edge(lambda, init_seq, "run_hetero8_srpde");

    // Avviso se n_i - edf_i < 1 in qualche iterazione: la stima di sigma_i^2 poggia su meno di un grado di liberta' residuo
    // (dati del supporto i quasi interpolati), anche quando il controllo n_i - edf_i <= 0 di xu_variance_step non scatta
    unsigned int n_low_rdf = 0;
    for (unsigned int k = 0; k < res.n_iter; ++k) {
        if (res.rdf_p_history[k] < 1.0 || res.rdf_a_history[k] < 1.0) n_low_rdf++;
    }
    if (n_low_rdf > 0) {
        std::cout << "  WARNING run_hetero8_srpde: n_i - edf_i < 1 in " << n_low_rdf << " of " << res.n_iter
                  << " iterations (last: n_p - edf_p = " << res.rdf_p_history.back() << ", n_a - edf_a = "
                  << res.rdf_a_history.back() << ")" << std::endl;
    }

    // Fit finale a (lambda, rho) finali
    weighted_srpde_fit(res, n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, rho, cfg);
    res.sigma_sq_p = sigma_sq_p;
    res.sigma_sq_A = sigma_sq_A;
    res.lambda_opt = lambda;
    res.gcv_scores = gcv_scores;
    return res;
}

// Mappa Phi(rho) = sigma_p^2(rho) / sigma_a^2(rho), per lo studio del punto fisso di run_hetero8_srpde: per ogni rho,
// lambda(rho) minimizza la GCV pesata (griglia lasca, poi griglia fine attorno al minimo lasco) e le varianze sono date dal
// passo delle varianze a (lambda(rho), rho). L'iterazione si ferma dove Phi(rho) = rho.
// Una riga per rho, colonne xu_rho_map_colnames; se n_i - edf_i <= 0 le colonne dopo lambda valgono NaN
inline const std::vector<std::string> xu_rho_map_colnames = {
    "rho", "lambda", "sigma_sq_p", "sigma_sq_a", "phi", "rss_bar_p", "rss_bar_a", "edf_p", "edf_a", "rdf_p", "rdf_a"};

inline matrix_t xu_rho_map(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                           const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                           const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                           const vector_t& y, const vector_t& u, const std::vector<double>& rho_seq,
                           const std::pair<double, double>& lasco_bounds, double lasco_step,
                           double fine_half_window, double fine_step, const ModelConfig& cfg) {

    check_zero_forcing(u, "xu_rho_map");
    const std::vector<double> lasco_seq = build_log10_seq(lasco_bounds.first, lasco_bounds.second, lasco_step);
    matrix_t out = matrix_t::Constant(rho_seq.size(), xu_rho_map_colnames.size(), std::numeric_limits<double>::quiet_NaN());

    for (size_t k = 0; k < rho_seq.size(); ++k) {
        const double rho = rho_seq[k];
        double lambda = xu_select_lambda(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lasco_seq, rho, cfg).first;
        const std::vector<double> fine_seq = build_fine_seq(lambda, lasco_bounds, fine_half_window, fine_step);
        lambda = xu_select_lambda(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, fine_seq, rho, cfg).first;
        out(k, 0) = rho;
        out(k, 1) = lambda;
        try {
            const XuVarianceStep vs = xu_variance_step(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, rho, cfg);
            check_rdf(vs.rdf_p, "n_p - edf_p", lambda, rho);
            check_rdf(vs.rdf_a, "n_a - edf_a", lambda, rho);
            out.row(k).tail(9) << vs.sigma_sq_p, vs.sigma_sq_a, vs.sigma_sq_p / vs.sigma_sq_a,
                                  vs.rss_bar_p, vs.rss_bar_a, vs.edf_p, vs.edf_a, vs.rdf_p, vs.rdf_a;
        } catch (const std::runtime_error& e) {
            std::cout << "  xu_rho_map: rho = " << rho << " skipped (" << e.what() << ")" << std::endl;
        }
    }
    return out;
}

/**************** FPIRLS A LAMBDA FISSATO, LAMBDA CON LA GCV: run_hetero9_srpde, run_hetero10_srpde ****************/

// FPIRLS a lambda fissato: a ogni iterazione il fit SRPDE pesato con il rho corrente e l'aggiornamento delle varianze con il
// passo delle varianze (xu_variance_step), fino alla convergenza delle varianze (variazione relativa <= cfg.tol).
// Se n_i - edf_i <= 0 la varianza del supporto i non e' definita: avviso a schermo, e restano le ultime varianze valide
inline HeteroSRPDEResults xu_fpirls(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                    const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                    const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                    const vector_t& y, const vector_t& u, double lambda,
                                    double init_sigma_sq_p, double init_sigma_sq_a, const ModelConfig& cfg) {
    HeteroSRPDEResults res;
    res.lambda_opt = lambda;
    res.sigma_sq_p = init_sigma_sq_p;
    res.sigma_sq_A = init_sigma_sq_a;
    bool converged = false;

    while (res.n_iter < cfg.max_iter && !converged) {
        const double rho = res.sigma_sq_p / res.sigma_sq_A;
        const XuVarianceStep vs = xu_variance_step(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, rho, cfg);
        push_iteration_history(res, vs, n_points, n_areal, D_matrix, R0, lambda, rho, cfg);
        res.n_iter++;

        if (vs.rdf_p <= 0.0 || vs.rdf_a <= 0.0) {
            std::cout << "  WARNING xu_fpirls: n_i - edf_i <= 0 at lambda = " << lambda << " (n_p - edf_p = "
                      << vs.rdf_p << ", n_a - edf_a = " << vs.rdf_a << ")" << std::endl;
            return res;
        }

        const double rel_change_p = std::abs(vs.sigma_sq_p - res.sigma_sq_p) / res.sigma_sq_p;
        const double rel_change_a = std::abs(vs.sigma_sq_a - res.sigma_sq_A) / res.sigma_sq_A;
        converged = std::max(rel_change_p, rel_change_a) <= cfg.tol;
        res.sigma_sq_p = vs.sigma_sq_p;
        res.sigma_sq_A = vs.sigma_sq_a;
    }

    if (!converged) {
        std::cout << "  WARNING xu_fpirls: no convergence in " << cfg.max_iter << " iterations at lambda = " << lambda
                  << " (relative tolerance " << cfg.tol << ")" << std::endl;
    }
    return res;
}

// Per ogni lambda di lambda_seq un FPIRLS a lambda fissato, con le stesse varianze iniziali; lambda minimizza gcv_criterion con
// il rho a convergenza dell'FPIRLS (report, Section 6; report hetero10, Section 6). Le storie restituite sono quelle del lambda
// scelto. Errore se la GCV non e' definita per nessun lambda della griglia
inline HeteroSRPDEResults xu_fpirls_gcv(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                        const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                        const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                        const vector_t& y, const vector_t& u,
                                        const std::vector<double>& lambda_seq, const ModelConfig& cfg,
                                        decltype(&compute_support_gcv) gcv_criterion, const std::string& caller) {

    check_zero_forcing(u, caller);
    const auto [init_sigma_sq_p, init_sigma_sq_a] = xu_initial_variances(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq, cfg);

    HeteroSRPDEResults res;
    vector_t gcv_scores(lambda_seq.size());
    double best_gcv = std::numeric_limits<double>::max();  // valore di gcv_criterion se la GCV non e' definita
    for (size_t idx = 0; idx < lambda_seq.size(); ++idx) {
        HeteroSRPDEResults fit = xu_fpirls(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq[idx],
                                           init_sigma_sq_p, init_sigma_sq_a, cfg);
        gcv_scores[idx] = gcv_criterion(n_points, n_areal, n_dofs, cfg.domain_area, D_matrix, Psi, R1, R0, y, u,
                                        lambda_seq[idx], fit.sigma_sq_p / fit.sigma_sq_A, cfg.random_seed_p, cfg.random_seed_A);
        if (gcv_scores[idx] < best_gcv) {
            best_gcv = gcv_scores[idx];
            res = std::move(fit);
        }
    }
    if (best_gcv == std::numeric_limits<double>::max()) {
        throw std::runtime_error(caller + ": the GCV is not defined for any lambda of the grid. Use larger values of lambda.");
    }
    warn_lambda_at_edge(res.lambda_opt, lambda_seq, caller);

    // Fit finale a (lambda, rho) scelti
    weighted_srpde_fit(res, n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, res.lambda_opt, res.sigma_sq_p / res.sigma_sq_A, cfg);
    res.gcv_scores = gcv_scores;
    return res;
}

// Hetero (v9): FPIRLS a lambda fissato, lambda scelto con la GCV per supporto
HeteroSRPDEResults run_hetero9_srpde(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                     const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                     const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                     const vector_t& y, const vector_t& u,
                                     const std::vector<double>& lambda_seq, const ModelConfig& cfg) {
    return xu_fpirls_gcv(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq, cfg, compute_support_gcv, "run_hetero9_srpde");
}

// Hetero (v10): come run_hetero9_srpde, con lambda scelto con la GCV del modello a effetti misti equivalente
HeteroSRPDEResults run_hetero10_srpde(unsigned int n_points, unsigned int n_areal, unsigned int n_dofs,
                                      const sparse_matrix_t& D_matrix, const sparse_matrix_t& Psi,
                                      const sparse_matrix_t& R1, const sparse_matrix_t& R0,
                                      const vector_t& y, const vector_t& u,
                                      const std::vector<double>& lambda_seq, const ModelConfig& cfg) {
    return xu_fpirls_gcv(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq, cfg, compute_mixed_gcv, "run_hetero10_srpde");
}

/***************************************************** I/O *****************************************************/

inline void save_fit_results(const std::string& dir_path, const std::string& suffix,
                             const HeteroSRPDEResults& res, bool is_single_variance) {
    std::string sfx = suffix.empty() ? "" : "_" + suffix;
    write_csv(dir_path + "f" + sfx + ".csv", res.f);
    write_csv(dir_path + "fn" + sfx + ".csv", res.fitted);

    if (is_single_variance) {
        save_scalar(dir_path + "sigma_sq" + sfx + ".csv", res.sigma_sq_p);
    } else {
        save_scalar(dir_path + "sigma_sq_p" + sfx + ".csv", res.sigma_sq_p);
        save_scalar(dir_path + "sigma_sq_a" + sfx + ".csv", res.sigma_sq_A);
        if (!res.obj_history.empty()) {
            write_csv(dir_path + "obj_history" + sfx + ".csv", res.obj_history);
            write_csv(dir_path + "loss_p_history" + sfx + ".csv", res.loss_p_history);
            write_csv(dir_path + "loss_a_history" + sfx + ".csv", res.loss_A_history);
            write_csv(dir_path + "loss_global_history" + sfx + ".csv", res.loss_global_history);
            write_csv(dir_path + "sigma_sq_p_history" + sfx + ".csv", res.sigma_sq_p_history);
            write_csv(dir_path + "sigma_sq_a_history" + sfx + ".csv", res.sigma_sq_A_history);
        }
        // Diagnostica del passo delle varianze (solo run_hetero8_srpde, run_hetero9_srpde e run_hetero10_srpde)
        if (!res.rho_history.empty()) {
            write_csv(dir_path + "rho_history" + sfx + ".csv", res.rho_history);
            write_csv(dir_path + "rss_bar_p_history" + sfx + ".csv", res.rss_bar_p_history);
            write_csv(dir_path + "rss_bar_a_history" + sfx + ".csv", res.rss_bar_a_history);
            write_csv(dir_path + "edf_p_history" + sfx + ".csv", res.edf_p_history);
            write_csv(dir_path + "edf_a_history" + sfx + ".csv", res.edf_a_history);
            write_csv(dir_path + "rdf_p_history" + sfx + ".csv", res.rdf_p_history);
            write_csv(dir_path + "rdf_a_history" + sfx + ".csv", res.rdf_a_history);
        }
    }
}

#endif
