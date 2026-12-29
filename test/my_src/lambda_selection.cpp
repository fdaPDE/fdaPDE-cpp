// This file is part of fdaPDE, a C++ library for physics-informed
// spatial and functional data analysis.

#include <fdaPDE/fdapde.h>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include "my_fun.h"

#include <chrono>
#include <fstream>

using namespace fdapde;
using matrix_t = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;
using vector_t = Eigen::Matrix<double, Eigen::Dynamic, 1>;
using sparse_matrix_t = Eigen::SparseMatrix<double>;

struct MethodSpec {
    std::string name;
    bool enabled;
};

int test_2();

int main() {
    test_2();
    return 0;
}

int test_2() {

    // ==================== 1. PARAMETRI GENERALI SIMULAZIONE ====================

    const std::string trial_number = "11";
    const unsigned int L = 10;   // lato del dominio [0, L]^2: fissa domain_area, non la mesh
    const double domain_area = static_cast<double>(L * L);

    const unsigned int sim_start = 1;
    const unsigned int n_sim = 50;

    const std::string R_path = "../../OneDrive - Politecnico di Milano/Corsi/PhD/Codice/models/COSP/space-only/Test_2/trial_" + trial_number + "/";


    // ==================== 2. PARAMETRI ALGORITMO FPIRLS ========================

    const bool init_with_residuals = false;

    ModelConfig cfg;
    cfg.domain_area = domain_area;
    cfg.random_seed = 37;
    cfg.random_seed_p = 17;
    cfg.random_seed_A = 23;
    cfg.tol = 1e-4;              // hetero8, hetero9 e hetero10: tolleranza relativa delta sulle varianze; hetero: tolleranza sulla funzione obiettivo
    cfg.max_iter = 50;
    cfg.verbose = false;
    cfg.init_with_residuals = init_with_residuals;


    // ==================== 3. SELEZIONE MODELLI DA ESEGUIRE =====================

    const bool hetero_fit     = false;
    const bool hetero8_fit    = false;
    const bool hetero9_fit    = false;
    const bool hetero10_fit   = true;
    const bool naive_fit      = false;
    const bool only_point_fit = false;
    const bool only_area_fit  = false;


    // ==================== 4. GRIGLIE LAMBDA (GCV) =============================

    const std::string gcv_seq_type = "fine"; // "lasco" o "fine"

    // Griglie di lambda (esponenti in base 10). lasco_bounds_default: griglia iniziale di hetero8
    // e, con gcv_seq_type = "lasco", dei modelli base; fine_bounds_gcv: griglie fini dei modelli (hetero8 la usa solo con
    // gcv_fixed_grid). Se il lambda scelto e' su un estremo della griglia il programma lo segnala; troppo in basso i modelli
    // tendono a interpolare i dati.
    const std::pair<double, double> lasco_bounds_default = {-8.0, 2.0};
    const double lasco_step_default = 0.50;
    const double fine_step_default  = 0.10;
    const double fine_half_window_xu = 2.0; // hetero8: semiampiezza (in decadi) della finestra fine mobile
    // hetero8: true = a ogni iterazione lambda si cerca su una griglia fissa, la stessa dei modelli base (fine_bounds_gcv,
    // o la griglia lasca con gcv_seq_type = "lasco"); false = griglia fine mobile, centrata nel lambda corrente
    const bool gcv_fixed_grid = false;

    // Mappa Phi(rho) per hetero8 (diagnostica del punto fisso, scritta in hetero8/rho_map.csv): griglia
    // rho = rho_hat * 10^e, con rho_hat stimato da hetero8 ed e da rho_map_bounds.first a .second a passo rho_map_step
    const bool run_rho_map = false;
    const std::pair<double, double> rho_map_bounds = {-2.0, 2.0};
    const double rho_map_step = 0.25;

    std::map<std::string, std::pair<double, double>> fine_bounds_gcv = {
        {"hetero",     {-8.0,  -1.0}},
        {"hetero8",    {-8.0,  -1.0}},
        {"hetero9",    {-8.0,  -1.0}},
        {"hetero10",   {-8.0,  -1.0}},
        {"naive",      {-8.0,  -1.0}},
        {"only_point", {-8.0,  -1.0}},
        {"only_area",  {-8.0,  -1.0}}
    };

    // ==================== POPOLAMENTO AUTOMATICO TABELLE =======================

    std::vector<MethodSpec> methods = {
        {"hetero",     hetero_fit},
        {"hetero8",    hetero8_fit},
        {"hetero9",    hetero9_fit},
        {"hetero10",   hetero10_fit},
        {"naive",      naive_fit},
        {"only_point", only_point_fit},
        {"only_area",  only_area_fit}
    };


    // ==================== SETUP MESH E FISICA ==================================

    // mesh: 26 nodi per lato su [0, L]^2, allineata alle celle areali (come mesh_name in Test_2.R)
    const std::string mesh_dir = "my_data/mesh/square_L10_26x26/";
    Eigen::Matrix<double, Dynamic, Dynamic> points = read_csv<double>(mesh_dir + "points.csv").as_matrix();
    Eigen::Matrix<int, Dynamic, Dynamic> elements = read_csv<int>(mesh_dir + "elements.csv").as_matrix();
    Eigen::Matrix<int, Dynamic, Dynamic> boundary = read_csv<int>(mesh_dir + "boundary.csv").as_matrix();
    elements.array() -= 1;
    Triangulation<2, 2> D(points, elements, boundary);

    std::cout << "Define the physics..." << std::endl;
    FeSpace Vh(D, P1<1>);
    TrialFunction f_trial(Vh);
    TestFunction v_test(Vh);
    auto a = integral(D)(dot(grad(f_trial), grad(v_test)));
    ZeroField<2> u_fun;
    auto F = integral(D)(u_fun * v_test);

    sparse_matrix_t R1 = a.assemble();
    sparse_matrix_t R0 = integral(D)(f_trial * v_test).assemble();
    vector_t u = F.assemble();
    unsigned int n_dofs = Vh.n_dofs();


    // ==================== CICLO SIMULAZIONI ====================================
    
    for (unsigned int sim = sim_start; sim <= n_sim; ++sim) {
        
        std::cout << "\nSIMULATION " << sim << " / " << n_sim << std::endl;
        std::string sim_dir = R_path + "results/sim_" + std::to_string(sim) + "/";

        GeoFrame geo_data(D);
        auto& l_point = geo_data.insert_scalar_layer<POINT>("l1", R_path + "locs.csv");
        auto& l_areal = geo_data.insert_scalar_layer<POLYGON>("l2", R_path + "incidence_mat.csv");
        l_point.load_csv<double>(sim_dir + "response_point.csv");
        l_areal.load_csv<double>(sim_dir + "response_areal.csv");

        unsigned int n_points = l_point.rows();
        unsigned int n_areal = l_areal.rows();
        unsigned int n = n_points + n_areal;

        vector_t y_point = l_point.col<double>(0).as_matrix();
        vector_t y_areal = l_areal.col<double>(0).as_matrix();
        vector_t y(n);
        y << y_point, y_areal;

        sparse_matrix_t Psi_point = internals::point_basis_eval(Vh, l_point.geometry<0>());
        auto [Psi_areal, D_areal] = internals::areal_basis_eval(Vh, l_areal.geometry<0>());

        std::vector<Eigen::Triplet<double>> triplets_Psi;
        for (int k = 0; k < Psi_point.outerSize(); ++k) {
            for (sparse_matrix_t::InnerIterator it(Psi_point, k); it; ++it) {
                triplets_Psi.emplace_back(it.row(), it.col(), it.value());
            }
        }
        for (int k = 0; k < Psi_areal.outerSize(); ++k) {
            for (sparse_matrix_t::InnerIterator it(Psi_areal, k); it; ++it) {
                triplets_Psi.emplace_back(it.row() + n_points, it.col(), it.value());
            }
        }
        sparse_matrix_t Psi(n, n_dofs);
        Psi.setFromTriplets(triplets_Psi.begin(), triplets_Psi.end());

        std::vector<Eigen::Triplet<double>> triplets_D;
        for (unsigned int i = 0; i < n_points; ++i) triplets_D.emplace_back(i, i, 1.0);
        for (unsigned int i = 0; i < n_areal; ++i) triplets_D.emplace_back(i + n_points, i + n_points, D_areal[i]);
        sparse_matrix_t D_matrix(n, n);
        D_matrix.setFromTriplets(triplets_D.begin(), triplets_D.end());


        double elapsed_s; 

        for (const auto& m : methods) {

            if (!m.enabled) continue;
            std::cout << "Running " << m.name << " selection..." << std::endl;
            std::string out_dir = sim_dir + m.name + "/";
            ensure_dir(out_dir);

            // griglia di lambda del modello (per hetero8 serve solo con gcv_fixed_grid)
            std::vector<double> lambda_seq;
            if (gcv_seq_type == "lasco" || fine_bounds_gcv.find(m.name) == fine_bounds_gcv.end()) {
                lambda_seq = build_log10_seq(lasco_bounds_default.first, lasco_bounds_default.second, lasco_step_default);
            } else {
                auto bounds = fine_bounds_gcv.at(m.name);
                lambda_seq = build_log10_seq(bounds.first, bounds.second, fine_step_default);
            }

            if (m.name == "hetero8" || m.name == "hetero9" || m.name == "hetero10") {

                auto t_start = std::chrono::high_resolution_clock::now();
                std::vector<double> final_lambda_seq;
                HeteroSRPDEResults res_xu;
                if (m.name == "hetero8") {
                    res_xu = run_hetero8_srpde(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u,
                                               lasco_bounds_default, lasco_step_default,
                                               fine_half_window_xu, fine_step_default,
                                               cfg, final_lambda_seq,
                                               gcv_fixed_grid ? lambda_seq : std::vector<double>{});
                } else {
                    auto run_model = (m.name == "hetero9") ? run_hetero9_srpde : run_hetero10_srpde;
                    res_xu = run_model(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq, cfg);
                    final_lambda_seq = lambda_seq;
                }

                auto t_end = std::chrono::high_resolution_clock::now();
                elapsed_s = std::chrono::duration<double>(t_end - t_start).count();                                

                std::string tag = "gcv_" + gcv_seq_type;
                write_csv(out_dir + "lambdas_seq_" + tag + ".csv", final_lambda_seq);
                write_csv(out_dir + "gcv_scores_" + gcv_seq_type + ".csv", res_xu.gcv_scores);
                save_scalar(out_dir + "lambda_opt_" + tag + ".csv", res_xu.lambda_opt);
                if (m.name == "hetero8") write_csv(out_dir + "lambda_history_gcv.csv", res_xu.lambda_history);
                save_scalar(out_dir + "time_" + tag + ".csv", elapsed_s);  // per hetero8, hetero9 e hetero10 questo e' il tempo totale.

                save_fit_results(out_dir, "gcv", res_xu, false);

                if (m.name == "hetero8" && run_rho_map) {
                    std::cout << "  --- Mappa Phi(rho)..." << std::endl;
                    const double rho_hat = res_xu.sigma_sq_p / res_xu.sigma_sq_A;
                    std::vector<double> rho_seq = build_log10_seq(rho_map_bounds.first, rho_map_bounds.second, rho_map_step);
                    for (double& r : rho_seq) r *= rho_hat;
                    matrix_t rho_map = xu_rho_map(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, rho_seq,
                                                  lasco_bounds_default, lasco_step_default,
                                                  fine_half_window_xu, fine_step_default, cfg);
                    write_csv(out_dir + "rho_map.csv", rho_map, xu_rho_map_colnames);
                }

            } else {
                std::cout << "  --- Criterion: gcv (" << gcv_seq_type << ")..." << std::endl;

                auto t_start = std::chrono::high_resolution_clock::now();

                vector_t scores(lambda_seq.size());
                for (size_t i = 0; i < lambda_seq.size(); ++i) {
                    scores[i] = gcv_score(m.name, n_points, n_areal, n_dofs,
                                          D_matrix, Psi, R1, R0, y, u, lambda_seq[i], cfg);
                }

                Eigen::Index min_idx;
                scores.minCoeff(&min_idx);
                double best_lambda = lambda_seq[min_idx];
                warn_lambda_at_edge(best_lambda, lambda_seq, m.name);

                auto t_end = std::chrono::high_resolution_clock::now();
                elapsed_s = std::chrono::duration<double>(t_end - t_start).count();

                std::string tag = "gcv_" + gcv_seq_type;
                write_csv(out_dir + "lambdas_seq_" + tag + ".csv", lambda_seq);
                write_csv(out_dir + "gcv_scores_" + gcv_seq_type + ".csv", scores);
                save_scalar(out_dir + "lambda_opt_" + tag + ".csv", best_lambda);
                save_scalar(out_dir + "time_selection_" + tag + ".csv", elapsed_s);
            }

                      
        }

    }
    return 0;
}