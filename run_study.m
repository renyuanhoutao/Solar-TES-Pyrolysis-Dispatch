function run_study(stage)
% RUN_STUDY  Reproduce the study starting from the single 2022 weather file.
% Run from the repository root. Use run_study("all") for a fresh full run.
% Run the named stages in the order below to work incrementally.
if nargin==0, stage="all"; end
stage=string(stage);
tasks=["cluster","baseline","calendar","sensitivity","supplement","check"];
assert(isscalar(stage) && any(stage==[tasks "all"]),'Unknown stage. See README.md.')
p=setup_project();
if stage~="check"
    assert(~isempty(which('kmeans')) && ~isempty(which('pdist2')), ...
      'Install Statistics and Machine Learning Toolbox.')
    if stage~="cluster"
        assert(~isempty(which('gurobi')),'Configure the Gurobi MATLAB interface and license before running dispatch.')
    end
end
if stage=="all"
    assert(isempty(dir(fullfile(p.out,'**','*.csv'))) && isempty(dir(fullfile(p.out,'**','*.mat'))),...
      'Previous study files found. Use a fresh checkout for a full run, or use a named stage.')
    stages=tasks;
else
    stages=stage;
end
for item=stages
    fprintf('\nRunning %s\n',item);
    switch item
        case "cluster"
            x=readmatrix(p.weather,'Range','A2:I8761');
            dates=datetime(2022,1,1)+hours((0:8759)');
            assert(isequal(x(:,1:4),[year(dates),month(dates),day(dates),hour(dates)]) && all(isfinite(x),'all'))
            cluster_seasonal;
            cluster_paired;
            compute_scores;
            correlation_check;
        case "baseline"
            require_file(p.ref,"cluster")
            run_baseline;
            baseline_tables;
        case "calendar"
            require_file(fullfile(p.base,'annual.csv'),"baseline")
            run_calendar;
            compare_dispatch_vs_ground_truth_fixed;
        case "sensitivity"
            require_file(fullfile(p.sens,'annual_metrics.csv'),"baseline")
            Revision_run_clustering_sensitivity("baseline");
            Revision_run_clustering_sensitivity("sensitivity");
            run_technical;
            run_resource_constraints_busuan;
            run_economics_yields_busuan;
            run_joint_char_busuan3;
            account_breakdown;
            run_matched_CD_busuan;
            run_additional_checks_busuan2;
            run_cross_CD_busuan3;
            run_pyro_ramp_busuan2;
            run_operability_busuan2;
            audit_supply_busuan2;
        case "supplement"
            require_file(fullfile(p.val,'dispatch_validation_tables_fixed.mat'),"calendar")
            require_file(fullfile(p.sens,'cluster','Baseline','Revision_Clustering_Baseline.mat'),"sensitivity")
            holdout_SW_MVK_busuan;
            chron_A_daily_busuan;
            run_chronological_D_busuan;
            validate_coverage;
            screen_spells_busuan3;
            run_low_spells_busuan3;
            chron_A_compare_busuan;
        case "check"
            verify_study;
    end
end
fprintf('Finished. Output directory: %s\n',p.out)
end

function require_file(f,stage)
assert(isfile(f),'Missing input. First complete the %s stage.',stage)
end
