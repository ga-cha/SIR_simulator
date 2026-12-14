% main.m
%
% Package based off https://github.com/yingqiuz/SIR_simulator
% Zheng, Ying-Qiu, et al. PLoS biol. 17.11 (2019): e3000495.
%
% Gabriella Chan 30/06/23
% gabriella.chan@monash.edu
% Monash University
%
% Simulates atrophy accrual due to the accumulation of misfolded
% protein aggregates, and correlates this with empirical data
%

function gene_corrs = main(clear_names, opt)
    % clear_names: clearance gene name string array
    % risk_names:  risk gene name string array
    % parc: accepts "DK", "S132", and "S332" only, for DK + aseg,
    %       Schaefer 100 + Tian S2 and Schaefer 300 + Tian S2
    % seed: seed region for misfolded protein injection
    % dbg:  debugging flag, switches output to console or file
    % vis:  visualisation flag
    % pf:   parfor flag
    % null: accepts "none", "spatial", and "rewired"
    arguments
        clear_names {mustBeText}
        opt.risk_names {mustBeText}
        opt.out {mustBeText} = '../results/gene_corrs.csv';
        opt.parc {mustBeText} = "S132" ;
        opt.seed {mustBeNonnegative}
        opt.init {mustBeNonnegative} = 1;
        opt.dbg {mustBeNumericOrLogical} = false;
        opt.vis {mustBeNumericOrLogical} = false;
        opt.pf {mustBeNumericOrLogical} = true;
        opt.null {mustBeText} = "none";
        opt.step {mustBeInteger} = 5;
    end

    % load workspace variables into parameter object 
    params = SIR_parameters(opt, clear_names);
    % % load gene expression data into genes parameter object
    % genes = SIR_genes(opt, clear_names);
    % start parallel pool
    p = gcp('nocreate'); 
    if (isempty(p) && params.pf == true)
        parpool('Threads'); 
    end

    % tic
    [gene_corrs, max_t] = run_sim(params);
    % toc

    if (opt.dbg)
        display(gene_corrs);
    else
        % write_async(gene_corrs, opt.out);

        % % write out max-T null
        % if ~isempty(max_t)
        %     out_dir = fileparts(opt.out);
        %     [~, name] = fileparts(opt.out);
        %     maxt_dir = out_dir + "_maxT";
        %     if ~isfolder(maxt_dir); mkdir(maxt_dir); end
        %     writematrix(max_t, fullfile(maxt_dir, name + ".csv"));
        % end
        sfx = "";
        if params.null == "spatial"; sfx = "_" + params.site_names; end
        names = [gene_objs(1).col_names, params.emp_atr.Properties.VariableNames, ...
            cellstr("p_" + params.null + sfx), cellstr("max_" + params.null + "_r" + sfx)];
        fprintf('C is %d wide, names has %d\n', size(C, 2), numel(names));
        gene_corrs = cell2table(C, "VariableNames", names);
        % gene_corrs = cell2table(C, "VariableNames", [gene_objs(1).col_names, ...
        %     params.emp_atr.Properties.VariableNames, cellstr("p_" + params.null + sfx), ...
        %     cellstr("max_" + params.null + "_r" + sfx)]);
        % gene_corrs = removevars(gene_corrs, ["t_max", "t_05"]);

        % max over pairs, one row per disorder (1 x 1000 for the other nulls, as before)
        max_t = reshape(max(vertcat(gene_objs.null_dist), [], 1), 1000, [])';
    end
end


% Iterates through all gene pairs and generates gene pair object.
% Gene correlations are assembled from collated list of gene objects
function [gene_corrs, max_t] = run_sim(params)
    % run SIR simulation for each gene pair
    n = params.n_risk * params.n_clear;
    gene_objs = SIR_gene.empty(n, 0);
    if params.pf
        parfor idx = 1:n
            gene = SIR_gene(params, idx);
            gene_objs(idx) = gene.run_gene(params);
        end
    else
        for idx = 1:n
            gene = SIR_gene(params, idx);
            gene_objs(idx) = gene.run_gene(params);
        end
    end

    [gene_corrs, max_t] = assemble_gene_corrs(params, gene_objs);
    assert (~isempty(gene_corrs));
end

% assemble table from gene pairs
function [gene_corrs, max_t] = assemble_gene_corrs(params, gene_objs)
    % collate correlation from each gene object into a single cell array
    gene_corr_cells = cell(length(gene_objs), 1);
    for i = 1:length(gene_objs)
        if isprop(gene_objs(i), 'gene_corr')
            gene_corr_cells{i} = gene_objs(i).gene_corr;
        end
    end
    % concatenate cell array into a single table
    C = vertcat(gene_corr_cells{:});
    max_t = [];
    if params.null == "none"
        gene_corrs = cell2table(C, "VariableNames", [gene_objs(1).col_names, ...
            params.emp_atr.Properties.VariableNames]);
    else
        gene_corrs = cell2table(C, "VariableNames", [gene_objs(1).col_names, ...
            params.emp_atr.Properties.VariableNames, "p_" + params.null, ...
            "max_" + params.null + "_r"]);
        gene_corrs = removevars(gene_corrs, ["t_max", "t_05"]);

        % elementwise max over pairs: 1 x n_null, one value per null map
        max_t = max(vertcat(gene_objs.null_dist), [], 1);
    end
end