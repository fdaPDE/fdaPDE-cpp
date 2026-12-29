// This file is part of fdaPDE, a C++ library for physics-informed
// spatial and functional data analysis.

#include <fdaPDE/fdapde.h>
#include <chrono>
#include <iostream>
#include <string>
#include <vector>
#include "my_fun.h"

using namespace fdapde;
using matrix_t = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;
using vector_t = Eigen::Matrix<double, Eigen::Dynamic, 1>;
using sparse_matrix_t = Eigen::SparseMatrix<double>;

// Test_3: hetero10, only_point e only_area nei casi (n_grid, rho): n_grid x n_grid celle areali sul dominio e
// rho = sigma_p^2 / sigma_a^2.
//    ./my_src/test_3                                   tutti i casi e tutte le simulazioni, in serie
//    ./my_src/test_3 <n_grid> <rho> <sim_start> <sim_end>   un caso, simulazioni da sim_start a sim_end
int main(int argc, char** argv) {

    // ==================== 1. PARAMETRI GENERALI SIMULAZIONE ====================

    const std::string trial_number = "2";
    const unsigned int L = 10;   // lato del dominio [0, L]^2: fissa domain_area, non la mesh

    // nomi delle cartelle dei casi, come in Test_3.R: results/grid_<n_grid>/rho_<rho>/
    std::vector<std::string> n_grid_seq = {"6", "8", "12"};
    std::vector<std::string> rho_seq = {"0.25", "1", "4"};
    unsigned int sim_start = 1;
    unsigned int sim_end = 30;

    if (argc == 5) {
        n_grid_seq = {argv[1]};
        rho_seq = {argv[2]};
        sim_start = std::stoi(argv[3]);
        sim_end = std::stoi(argv[4]);
    } else if (argc != 1) {
        std::cerr << "Uso: test_3 [<n_grid> <rho> <sim_start> <sim_end>]" << std::endl;
        return 1;
    }

    const std::string R_path = "../../OneDrive - Politecnico di Milano/Corsi/PhD/Codice/models/COSP/space-only/Test_3/trial_" + trial_number + "/";


    // ==================== 2. MODELLI E PARAMETRI ===============================

    const std::vector<std::string> methods = {"hetero10", "only_point", "only_area"};

    ModelConfig cfg;
    cfg.domain_area = static_cast<double>(L * L);
    cfg.random_seed = 37;
    cfg.random_seed_p = 17;
    cfg.random_seed_A = 23;
    cfg.tol = 1e-4;              // hetero10: tolleranza relativa delta sulle varianze
    cfg.max_iter = 50;
    cfg.verbose = false;
    cfg.init_with_residuals = false;

    const std::vector<double> lambda_seq = build_log10_seq(-8.0, -1.0, 0.10);
    const std::string tag = "gcv_fine";


    // ==================== 3. SETUP MESH E FISICA ===============================

    // mesh: 25 nodi per lato su [0, L]^2, allineata alle celle areali di tutti i casi (come mesh_name in Test_3.R)
    const std::string mesh_dir = "my_data/mesh/square_L10_25x25/";
    Eigen::Matrix<double, Dynamic, Dynamic> points = read_csv<double>(mesh_dir + "points.csv").as_matrix();
    Eigen::Matrix<int, Dynamic, Dynamic> elements = read_csv<int>(mesh_dir + "elements.csv").as_matrix();
    Eigen::Matrix<int, Dynamic, Dynamic> boundary = read_csv<int>(mesh_dir + "boundary.csv").as_matrix();
    elements.array() -= 1;
    Triangulation<2, 2> D(points, elements, boundary);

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

    auto elapsed_s = [](auto t_start) {
        return std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
    };


    // ==================== 4. CICLO SUI CASI ====================================

    for (const auto& n_grid : n_grid_seq) {

        // locazioni e celle areali non dipendono da rho ne' dalla simulazione
        const std::string grid_dir = R_path + "results/grid_" + n_grid + "/";
        GeoFrame geo_data(D);
        auto& l_point = geo_data.insert_scalar_layer<POINT>("l1", R_path + "locs.csv");
        auto& l_areal = geo_data.insert_scalar_layer<POLYGON>("l2", grid_dir + "incidence_mat.csv");
        sparse_matrix_t Psi_point = internals::point_basis_eval(Vh, l_point.geometry<0>());
        auto [Psi_areal, D_areal] = internals::areal_basis_eval(Vh, l_areal.geometry<0>());

        unsigned int n_points = Psi_point.rows();
        unsigned int n_areal = Psi_areal.rows();
        unsigned int n = n_points + n_areal;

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

        for (const auto& rho : rho_seq) {
            for (unsigned int sim = sim_start; sim <= sim_end; ++sim) {

                std::cout << "\nn_grid = " << n_grid << ", rho = " << rho << ", simulation " << sim << std::endl;
                const std::string sim_dir = grid_dir + "rho_" + rho + "/sim_" + std::to_string(sim) + "/";
                vector_t y(n);
                y << read_csv<double>(sim_dir + "response_point.csv").as_matrix().col(0),
                     read_csv<double>(sim_dir + "response_areal.csv").as_matrix().col(0);

                for (const auto& method : methods) {

                    std::cout << "Running " << method << "..." << std::endl;
                    const std::string out_dir = sim_dir + method + "/";
                    ensure_dir(out_dir);
                    const bool is_single_variance = (method != "hetero10");

                    HeteroSRPDEResults res;
                    std::vector<double> scores;
                    double lambda_opt;
                    auto t_start = std::chrono::high_resolution_clock::now();
                    if (is_single_variance) {
                        for (double lambda : lambda_seq) {
                            scores.push_back(gcv_score(method, n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda, cfg));
                        }
                        lambda_opt = lambda_seq[std::min_element(scores.begin(), scores.end()) - scores.begin()];
                        warn_lambda_at_edge(lambda_opt, lambda_seq, method);
                        res = dispatch_model(method, n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_opt, cfg);
                    } else {
                        res = run_hetero10_srpde(n_points, n_areal, n_dofs, D_matrix, Psi, R1, R0, y, u, lambda_seq, cfg);
                        scores = std::vector<double>(res.gcv_scores.begin(), res.gcv_scores.end());
                        lambda_opt = res.lambda_opt;
                    }
                    save_scalar(out_dir + "time_" + tag + ".csv", elapsed_s(t_start));

                    write_csv(out_dir + "lambdas_seq_" + tag + ".csv", lambda_seq);
                    write_csv(out_dir + "gcv_scores_fine.csv", scores);
                    save_scalar(out_dir + "lambda_opt_" + tag + ".csv", lambda_opt);
                    save_fit_results(out_dir, "gcv", res, is_single_variance);
                }
            }
        }
    }
    return 0;
}
