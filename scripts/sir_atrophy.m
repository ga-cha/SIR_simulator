% sir_atrophy.m  (optimised)
%
% Gabriella Chan 28/06/23
%
% Takes normal and misfolded protein over time and returns simulated atrophy.
%
% CHANGE: output is SUBSAMPLED every params.step columns, i.e.
% n_rois x ceil(t/params.step), equal to the old sim_atrophy(:, 1:step:end).
% Because everything is linear, cumsum is taken before the deafferentation
% matmul and the log, so those only run on the columns that are used.
% The time resolution is set once, in params.step (see SIR_parameters).

function sim_atrophy = sir_atrophy(params, proteins, vis)
    step_ = params.step;

    n_rois = params.n_rois;
    dt = params.dt;

    r_mis = proteins.r_mis;
    ratio = r_mis ./ (proteins.r_nor + r_mis);
    ratio(r_mis < 1) = 0;                       % also removes NaNs

    k2 = 0.5;
    k1 = 1 - k2;

    weights = params.sc_weight ./ sum(params.sc_weight, 2);

    inc  = -expm1(-ratio * dt);                 % 1 - exp(-ratio*dt)
    cinc = cumsum(inc, 2);                      % cumulative direct increments

    idx  = 1:step_:size(cinc, 2);
    % deafferentation lags one time step: cumulative up to column (idx-1)
    prev = [zeros(n_rois, 1), cinc(:, idx(2:end) - 1)];

    % sim_atrophy = log1p(k1 * cinc(:, idx) + k2 * (weights * prev));
    sim_atrophy = log(k1 * cinc(:, idx) + k2 * (weights * prev) + eps);
    sim_atrophy = sim_atrophy - min(min(sim_atrophy));
    % sim_atrophy = k1 * cinc(:, idx) + k2 * (weights * prev);


    if vis && params.null == "none"
        plot_protein(proteins, sim_atrophy, params.roi_size, step_);
    end
end

function plot_protein(proteins, sim_atrophy, roi_size, step_)
    figure('Position', [150 150 1500 600], 'Color', 'white');
    subplot(1, 3, 1);
    plot((proteins.r_mis ./roi_size)');
    t = title ("Rmis/ROIsize dt");
    t.FontWeight = 'normal';
    xlabel("t")
    ylabel("atrophy")

    subplot(1, 3, 2);
    plot((proteins.r_mis ./(proteins.r_nor + proteins.r_mis))');
    t = title ("Rmis/Rnor+mis dt");
    t.FontWeight = 'normal';
    xlabel("t")
    ylabel("atrophy")

    subplot(1, 3, 3);
    plot(1:step_:(size(sim_atrophy, 2)-1)*step_+1, sim_atrophy');
    t = title ("simulated atrophy dt");
    t.FontWeight = 'normal';
    xlabel("t")
    ylabel("atrophy")
end
