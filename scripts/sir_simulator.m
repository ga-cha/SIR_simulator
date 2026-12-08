% sir_simulator.m  (optimised)
%
% Package based off https://github.com/yingqiuz/SIR_simulator
% Zheng, Ying-Qiu, et al. PLoS biol. 17.11 (2019): e3000495.
%
% Same interface and outputs as the original (proteins.r_nor, proteins.r_mis,
% both n_rois x t). Dense formulation: path state is tracked as the outflow
% G = s .* e, which removes the separate outflow/inflow/update passes, and
% both species are advanced together.

function proteins = sir_simulator(params, gene, vis)

    % unpack parameters
    v = params.v;
    dt = params.dt;
    t = params.t;
    init_number = params.init_number;
    prob_exit = params.prob_exit;
    trans_rate = params.trans_rate;
    sc_weight = params.sc_weight;
    sc_length = params.sc_length;
    roi_size = params.roi_size;
    n_rois = params.n_rois;
    seed = params.seed;
    beta_coeff = params.beta_coeff;

    %% Precompute mobility and synthesis/clearance rates
    scaled_sc = sum(sc_weight)' ./ max(sum(sc_weight));
    prob_stay = 1 - scaled_sc .* prob_exit;

    weights = (1 - prob_stay) .* sc_weight + prob_stay .* diag(sum(sc_weight, 2));
    weights = weights ./ sum(weights, 2);       % Normalize rows
    weights(eye(n_rois, 'logical')) = 0;        % Remove self-loops

    clearance_rate = normcdf(zscore(gene.clear_gene));
    synthesis_rate = normcdf(zscore(gene.risk_gene));

    alpha_ = (synthesis_rate .* roi_size) .* dt;        % Synthesis term
    beta_ = exp(-(beta_coeff .* clearance_rate) .* dt); % Clearance term
    s_ = 1 ./ sc_length .* dt .* v; s_(isinf(s_)) = 0;  % Path movement term
    w_ = weights .* dt;                                 % Region-to-path movement term
    gamma_ = trans_rate ./ roi_size .* dt;              % Misfolding probability

    %% Normal protein steady state (closed form)
    C = diag(1 ./ beta_) - eye(n_rois) + diag(sum(w_, 2));
    r_ss = (C - w_') \ (alpha_ ./ beta_);

    %% Dense, fused formulation
    % Only the flow OUT of each path ever matters, so track G = s_ .* e
    % instead of the path content e. Then
    %   e_new = e - s.*e + r.*w   <=>   G_new = G.*(1-s) + r.*(s.*w)
    %   inflow to region j        =   sum_i G(i,j)
    % (paths with s == 0 never release anything, so G = 0 there, which is
    % exactly what the original does). Normal and misfolded species are
    % stacked along dim 3 so each step is a handful of calls.
    s_ = full(s_);  w_ = full(w_);
    K  = 1 - s_;                                % path retention
    SW = s_ .* w_;                              % path loading, pre-multiplied
    om = 1 - sum(w_, 2);                        % region retention
    sgn = [-1, 1];                              % misfolding: normal loses, misfolded gains
    A = [alpha_, zeros(n_rois, 1)];             % synthesis only adds normal protein

    G = zeros(n_rois, n_rois, 2);
    G(:, :, 1) = r_ss .* w_ .* (s_ ~= 0);       % = s_ .* e_steady_state

    X = [r_ss, zeros(n_rois, 1)];               % columns: normal, misfolded
    X(seed, 2) = init_number;

    Xall = zeros(2 * n_rois, t);                % [normal; misfolded] over time
    Xall(:, 1) = X(:);
    r_fill = r_ss;                              % for plot_propagation

    exp_clear = exp(-clearance_rate);

    %% Time loop
    for i = 1:t-1
        inflow = reshape(sum(G, 1), n_rois, 2);                 % path -> region
        nm = X(:, 1) .* exp_clear .* (-expm1(-X(:, 2) .* gamma_));  % newly misfolded
        G  = G .* K + reshape(X, n_rois, 1, 2) .* SW;           % region -> path
        X  = (X .* om + inflow + nm .* sgn) .* beta_ + A;
        Xall(:, i+1) = X(:);
    end

    r_nor = Xall(1:n_rois, :);
    r_mis = Xall(n_rois+1:end, :);

    proteins.r_nor = r_nor;
    proteins.r_mis = r_mis;

    if vis && params.null == "none"
        plot_propagation(r_fill, r_nor, r_mis);
    end
end

function plot_propagation (r_fill, r_nor, r_mis)
    figure('Position', [200 200 1500 600], 'Color', 'white');
    subplot(1, 3, 1);
    plot(r_fill');
    t = title ("Steady state");
    t.FontWeight = 'normal';
    xlabel("t");
    ylabel("N_i");

    subplot(1, 3, 2);
    plot(r_nor');
    t = title ("N_i");
    t.FontWeight = 'normal';
    xlabel("t");
    ylabel("N_i");

    subplot(1, 3, 3);
    plot(r_mis');
    t = title ("M_i");
    t.FontWeight = 'normal';
    xlabel("t");
    ylabel("M_i");
    ylim([0 30000])
end