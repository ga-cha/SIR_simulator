% sir_corr.m  (optimised)
%
% Gabriella Chan 28/06/23
%
% Given simulated atrophy, calculates similarity with empirical atrophy.
%
% CHANGE: sim_atrophy is already subsampled every params.step columns by
% sir_atrophy, so both files read the same resolution from params.step.
% Pearson correlation is done as one matrix product; max_corr is built in
% one vectorised step.

function gene = sir_corr(params, gene, sim_atrophy)

    step_ = params.step;                        % time resolution (shared with sir_atrophy)

    emp = table2array(params.emp_atr);          % n_rois x n_sites

    % (time series x sites)
    all_corrs_p = fast_pearson(sim_atrophy, emp);

    gene = compute_max_corr(params, gene, all_corrs_p);

    if params.null == "none"
        c1 = all_corrs_p(:, 1);
        gene.t_max = (find(c1 >= max(c1), 1) - 1) * step_ + 1;
        gene.t_05  = (find(c1 >= 0.5, 1) - 1) * step_ + 1;
    end

    if params.vis && params.null == "none"
        max_atr = sim_atrophy(:, gene.max_corr.site_t);   % rois x sites
        all_corrs_s = corr(sim_atrophy, emp, 'Type', 'Spearman');

        figure('Position', [100 100 500 1000], 'Color', 'white');
        subplot(2, 1, 1);
        plot_corrs(gene, all_corrs_p, all_corrs_s, step_);
        subplot(2, 1, 2);
        plot_scatter(params, gene, max_atr);
    end
end

function R = fast_pearson(X, Y)
    % X: n x T, Y: n x S -> T x S. Matches corr(X, Y), incl. NaN for
    % constant columns.
    X = X - mean(X, 1);  X = X ./ vecnorm(X);
    Y = Y - mean(Y, 1);  Y = Y ./ vecnorm(Y);
    R = X' * Y;
end

function gene = compute_max_corr(params, gene, all_corrs)
    % gene.max_corr: table [site_name, site_corr, site_t] x sites
    [site_max, site_t] = max(all_corrs, [], 1);
    gene.max_corr = table(params.site_names(:), site_max(:), site_t(:), ...
        'VariableNames', {'site_name', 'site_corr', 'site_t'});
end

function plot_corrs(gene, all_corrs_p, all_corrs_s, step_)
    corrs_p = all_corrs_p;
    corrs_s = all_corrs_s;

    n_pts = min(floor(2000/step_), size(corrs_p, 1));   % limit x axis for vis
    t_axis = 1:step_:(n_pts-1)*step_+1;
    hold on;
    plot(t_axis, corrs_p(1:n_pts, :), 'LineWidth', 1.5);
    plot(t_axis, corrs_s(1:n_pts, :), 'LineWidth', 1.5);

    t = title ({"Correlation over time"});
    xlabel("t");
    ylabel("correlation");
    ylim([0 0.8]);
end

function plot_scatter(params, gene, max_atr)
    hold on;
    % n_sites = params.n_sites;
    n_sites = 1;
    colors = lines(n_sites);
    for i = 1:n_sites
        sim_atr = max_atr(:, i);
        emp_atr = params.emp_atr{:, i};
        scatter(sim_atr, emp_atr, 25, colors(i,:), 'filled', 'MarkerFaceAlpha', 0.7);
        plot_bestfit(sim_atr, emp_atr, c=colors(i, :));
    end

    t = title ({"GMV at peak correlation"});
    xlabel("simulated GMV")
    ylabel('empirical GMV')
    hold off;
end


function plot_video(params, sim_atrophy, all_corrs_p, all_corrs_s, step_, max_t)
    % creates an animated video showing both scatter plot and correlation plot evolving through time
    % Left panel: correlation plot building up over time (Pearson and Spearman)
    % Right panel: scatter plot with moving dots as atrophy evolves
    % Automatically exports video to 'sir_simulation.mp4'
    
    % Setup figure
    fig = figure('Position', [100 100 500 500], 'Color', 'white');
    
    % Setup video writer
    v = VideoWriter('sir_simulation.avi', 'Motion JPEG AVI');
    v.FrameRate = 10;
    v.Quality = 90;
    open(v);
    
    % Calculate time points and data ranges
    n_timepoints = size(all_corrs_p, 1);
    
    max_timepoint = min(ceil(max_t/step_), n_timepoints);
    
    corrs_p = all_corrs_p(:, 1);  % Pearson, lme beta only
    corrs_s = all_corrs_s(:, 1);  % Spearman, lme beta only
    % emp_atr = params.emp_atr{:, 1};  % empirical atrophy
    
    % Pre-calculate scatter plot data only up to max_timepoint
    % sim_atr_data = zeros(params.n_rois, max_timepoint);
    % for t = 1:max_timepoint
    %     sim_atr_data(:, t) = normalize(sim_atrophy(:, (t-1)*step_+1));
    % end
    
    % Set up axis limits based on data range up to max_timepoint
    max_corr = max([max(corrs_p(1:max_timepoint)), max(corrs_s(1:max_timepoint))]);
    corr_ylim = [0, max(0.8, max_corr * 1.1)];
    % scatter_xlim = [min(sim_atr_data,[],1)' * 1.1, max(sim_atr_data,[],1)' * 1.1];
    % scatter_ylim = [min(emp_atr) * 1.1, max(emp_atr) * 1.1];

    colors = lines(3);            % match colors
    for t = 10:10:max_timepoint
        clf(fig);  % Clear figure
        
        % subplot: Correlation over time
        % subplot(2, 1, 1);
        hold on;
        
        % Plot correlations up to current time point
        time_axis = 1:step_:t*step_;
        plot(time_axis, corrs_p(1:t), 'Color', colors(1,:), 'LineWidth', 1.5, 'DisplayName', 'Pearson');
        plot(time_axis, corrs_s(1:t), 'Color', colors(2,:), 'LineWidth', 1.5, 'DisplayName', 'Spearman');

        % Highlight current points
        plot(t*step_, corrs_p(t), 'o', 'MarkerSize', 6, 'MarkerFaceColor', colors(1,:), 'MarkerEdgeColor', colors(1,:));
        plot(t*step_, corrs_s(t), 'o', 'MarkerSize', 6, 'MarkerFaceColor', colors(2,:), 'MarkerEdgeColor', colors(2,:));

        legend({'Pearson', 'Spearman'}, 'Location', 'southeast');

        xlim([1, max_timepoint*step_]);
        ylim(corr_ylim);
        xlabel('t');
        ylabel('correlation');
        title(sprintf('Correlation over time (t = %d)', t*step_));
        hold off;
        
        % subplot: Scatter plot at current time
        % subplot(2, 1, 2);
        % hold on;
        % 
        % % Plot scatter
        % scatter(sim_atr_data(:, t), emp_atr, 25, colors(1,:), 'filled', 'MarkerFaceAlpha', 0.7);
        % plot_bestfit(sim_atr_data(:, t), emp_atr, c=colors(1, :));
        % current_corr = corr(sim_atr_data(:, t), emp_atr, 'Type', 'Pearson');
        % 
        % xlim(scatter_xlim(t, :));
        % ylim(scatter_ylim);
        % xlabel('simulated GMV');
        % ylabel('empirical GMV (z score)');
        % title(sprintf('GMV at time %d (r = %.2f)', t*step_, current_corr));
        % hold off;
        
        % pause(0.1); % Pause for visualization
        % Capture frame for video export
        frame = getframe(fig);
        writeVideo(v, frame);
        drawnow;
    end
    
    % Close video writer
    close(v);
end

