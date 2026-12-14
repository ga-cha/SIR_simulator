% SIRparameters.m
%
% Gabriella Chan 25/06/24
% gabriella.chan@monash.edu
%
% Introduce Parameter Object for SIR simulator main
% Holds model tuning parameters, parcellation data and atrophy data
% 

classdef SIR_parameters
    properties
        %% input parameters (inside parenthesis are values used in Zheng 2019 paper)
        % model tuning parameters
        % adjusted are median values from Xiao (2025) 
        v = 0.1;                % v: speed (1)
        dt = 0.01;              % dt: time step (0.01)
        t = 10000;              % T_total: total time steps (20000)
        init_number;            % init_number: number of injected misfolded alpha-syn (1)
        prob_exit = 0.3;        % prob_stay: the probability of staying in the same region per unit time (0.5)
        trans_rate = 2;         % trans_rate: a scalar value, controlling the baseline infectivity
        beta_coeff = 1;         % GC: many preliminary results obtained with 1/sqrt(2)
        step;                   % GC: Run resolution, correlations are calculated every N steps

        % user input parameters
        sc_length;              % sconnLen: structural connectivity matrix (length) (estimated from HCP data)
        sc_weight;              % sconnDen: structural connectivity matrix (strength) (estimated from HCP data)
        roi_size;               % ROIsize: region sizes (voxel counts)
        n_rois;                 % N_regions: number of regions (42)
        seed;                   % seed: seed region of misfolded alpha-syn injection (choose as you like? (^?^)= here substantia nigra)
        emp_atr = table();      % empirical atrophy, indexed by site_name
        n_sites;                % derived from emp_atr, here for convenience
        site_names;             % derived from emp_atr, here for convenience

        % gene expression data
        gene_expr;
        risk_names;
        clear_names;
        clear_genes;    % normalised gene expression (zscore, N_regions * 1 vector) (empirical clear_gene expression)
        risk_genes;     % normalised gene expression (zscore, N_regions * 1 vector) (empirical risk_gene expression)
                        % gene tables are indexed as T(:, ["gene1", "gene2"])
        n_risk;
        n_clear;                                            

        % flags and null parameters
        vis;                    % visualisation flag
        pf;                     % parfor flag
        null = "none";          % null flag
        null_weight;            % rewired null sc weights
        null_atr_z;             % spatial null maps (n_rois x 1000), columns centred and unit-norm
        % null_genes;             % null gene expression

        ws;
    end

    methods 
        function self = SIR_parameters(opt, clear_names)
            self.ws = '../data/workspace_' + opt.parc + '.mat';

            self.vis = opt.vis;
            self.pf = (opt.pf && ~opt.vis); % visualisation unavailable with parfor
            self.null = opt.null;
            self.step = opt.step;
                    
            load(self.ws, 'roi_size');
            self.roi_size = roi_size;
            self.n_rois = length(roi_size);
            self.init_number = opt.init;

            self = self.set_seed(opt);
            self = self.set_netw(self.ws);
            self = self.set_emp_atr(self.ws);

            load(self.ws, 'gene_expr');
            self.gene_expr = gene_expr;
            self = self.set_gene_names(opt, clear_names, self.ws);
            self = self.set_gene_expr();
            
            self.n_sites = width(self.emp_atr);
            self.site_names = string(self.emp_atr.Properties.VariableNames);
            if self.null == "spatial"
                self = self.set_spatial_null();
            elseif self.null == "rewired"
                self = self.set_rewired_null();
            end
        end

        function self = set_gene_names(self, opt, clear_names, ws)
            risk_names = set_risk_names(self, opt, ws);

            % mask out gene names that don't exist
            % then generate gene expression table of masked genes only
            clear_mask = ismember(clear_names, self.gene_expr.Properties.VariableNames);
            self.clear_names = clear_names(clear_mask);
            self.n_clear = width(self.clear_names);

            risk_mask = ismember(risk_names, self.gene_expr.Properties.VariableNames);
            self.risk_names = risk_names(risk_mask);
            self.n_risk = width(self.risk_names);

            assert(opt.vis == false | (length(risk_names) + length(clear_names) < 5), ...
                "It is not recommended to visualise this many combinations")
            assert (~isempty(self.clear_names) && ~isempty(self.risk_names), ...
                "No valid gene combinations");

            % preslice gene name variables for parfor
            self.risk_names = parallel.pool.Constant(self.risk_names);
            self.clear_names = parallel.pool.Constant(self.clear_names);
        end

        function risk_names = set_risk_names(self, opt, ws) % self is necessary     
            if isfield(opt, 'risk_names')
                risk_names = opt.risk_names;
            elseif opt.parc == "S132_PCA"               % 65 risk PCs
                risk_names = self.gene_expr.Properties.VariableNames(1:65);
            elseif opt.parc == "S332_PCA"           % 165 risk PCs
                risk_names = self.gene_expr.Properties.VariableNames(1:165);
            else
                load(ws, 'all_risk_names')
                risk_names = all_risk_names;
                % risk_names = all_risk_names(1:5);
                % risk_names = string(self.gene_expr.Properties.VariableNames);
            end
            
        end

        function self = set_gene_expr(self)
            self.clear_genes = self.gene_expr(:, string(self.clear_names.Value));
            self.risk_genes = self.gene_expr(:, string(self.risk_names.Value));

            % preslice gene expression variables for parfor
            self.risk_genes = parallel.pool.Constant(table2array(self.risk_genes));
            self.clear_genes = parallel.pool.Constant(table2array(self.clear_genes));
        end

        function self = set_seed(self, opt)
            % Sets seed, default left hippocampus
            if isfield(opt, 'seed')
                assert(opt.seed <= self.n_rois, ...
                    "Seed is not set to a valid region");
                self.seed = opt.seed;
            else
                if self.n_rois == 41         % DK + aseg
                    self.seed = 41;
                elseif self.n_rois == 66     % Schaefer 100 + Tian S2
                    self.seed = 51;
                elseif self.n_rois == 166    % Schaefer 300 + Tian S2
                    self.seed = 151;
                else
                    error("Accepts DK + aseg or Schaefer100/300 + Tian S2 only");
                end
            end
        end

        function self = set_netw(self, ws)
            load(ws, 'ifod_l_35', 'ifod_w_35');
            self.sc_length = ifod_l_35;
            self.sc_weight = ifod_w_35;
        end

        function self = set_emp_atr(self, ws)
            load(ws, 'emp_atr_multidis');    
            self.emp_atr = emp_atr_multidis;
        end

        % function self = set_spatial_null(self)
        %     % Load the spatial null maps once. Each column is centred and
        %     % scaled to unit norm, so the correlation of a simulated series
        %     % with every null map is one matrix product (see sir_null_corr).
        %     load(self.ws, 'null_atr_smth');
        %     null_atr = null_atr_smth;
        %     if istable(null_atr); null_atr = table2array(null_atr); end
        %     assert(size(null_atr, 2) == 1000, ...
        %         "Expected 1000 spatial null maps, found %d", size(null_atr, 2));
        %     null_atr = null_atr - mean(null_atr, 1);
        %     self.null_atr_z = null_atr ./ vecnorm(null_atr);
        % end

        function self = set_spatial_null(self)
            % One file per null, one column per disorder. null_atr_z is
            % n_rois x 1000 x n_sites, each map centred and unit-norm.
            n_null = 1000;
            null_atr = zeros(self.n_rois, n_null, self.n_sites);
            for n = 1:n_null
                s = load(sprintf('../data/spatial_null/null_atr_%d.mat', n));
                f = fieldnames(s);
                m = s.(f{1});
                if istable(m); m = table2array(m); end
                null_atr(:, n, :) = reshape(m, self.n_rois, 1, self.n_sites);
            end
            null_atr = null_atr - mean(null_atr, 1);
            self.null_atr_z = null_atr ./ vecnorm(null_atr, 2, 1);
        end

        function self = set_rewired_null(self)
            if self.null == "rewired"
                load(self.ws, 'null_l', 'null_w');
                self.sc_length = null_l;
                self.null_weight = null_w;
                % self.emp_atr = self.emp_atr(:, 1);
            end
            self.n_sites = width(self.emp_atr);
            self.site_names = string(self.emp_atr.Properties.VariableNames);
        end

        function self = set_gene_null(self, n)
            load(sprintf('../data/null_gene_smth/null_genes_%d.mat', n), 'null_genes');
            self.gene_expr = null_genes;

            self = self.set_gene_expr();
        end
    end
end