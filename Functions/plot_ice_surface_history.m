%
% out = plot_ice_surface_history(ice_history)
% out = plot_ice_surface_history(ice_history,'sample_elevation_m',sample_elevation_m)
% out = plot_ice_surface_history({ice_history1,ice_history2,...})
%
% Plots one or more ice-surface histories produced by the IceSurface
% history-generation functions:
%
%   make_ice_surface_history.m
%   linear_ice_surface_history.m
%   ice_surface_piecewise.m
%   ice_surface_cyclic.m
%   ice_surface_imported.m
%
% SINGLE-HISTORY MODE
%
% For a single ice_history, the function can show:
%   1. ice-surface elevation through time;
%   2. sample-specific cover depth through time, if sample elevations or
%      cover fields are available;
%   3. sample-specific exposure/burial state through time, if cover fields
%      are available.
%
% MULTI-HISTORY MODE
%
% If a cell array of ice histories is supplied, the function overlays their
% ice-surface elevations in one panel. This is useful for comparing
% piecewise, cyclic and imported histories.
%
% OPTIONAL NAME-VALUE INPUTS
%
% 'sample_elevation_m'
%   Scalar/vector of sample elevations or positions in m, relative to the
%   same datum as ice_history.ice_surface_m. If cover histories are not
%   already stored in ice_history, they are calculated with
%   ice_surface_to_sample_cover.m.
%
% 'sample_labels'
%   Optional labels for the sample-elevation lines / exposure-state rows.
%
% 'show_cover'
%   true/false. Default = true. Only used for single-history plots.
%
% 'show_exposure'
%   true/false. Default = true. Only used for single-history plots.
%
% 'title_text'
%   Optional figure title text.
%
% 'save_name'
%   Optional base filename for saving the figure. If empty, the figure is
%   not saved.
%
% 'out_dir'
%   Output folder for saved figure. Default = 'Results'.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = plot_ice_surface_history(ice_history,varargin)

% Check inputs
if nargin < 1
    error('plot_ice_surface_history requires an ice_history structure or a cell array of structures.');
end

% Parse optional inputs
p = inputParser;
p.FunctionName = 'plot_ice_surface_history';

addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'sample_labels',{},@(x) isempty(x) || iscell(x) || isstring(x));
addParameter(p,'show_cover',true,@(x) islogical(x) || isnumeric(x));
addParameter(p,'show_exposure',true,@(x) islogical(x) || isnumeric(x));
addParameter(p,'title_text','',@(x) ischar(x) || isstring(x));
addParameter(p,'save_name','',@(x) ischar(x) || isstring(x));
addParameter(p,'out_dir','Results',@(x) ischar(x) || isstring(x));

parse(p,varargin{:});

sample_elevation_m = p.Results.sample_elevation_m;
sample_labels = p.Results.sample_labels;
show_cover = logical(p.Results.show_cover);
show_exposure = logical(p.Results.show_exposure);
title_text = char(p.Results.title_text);
save_name = char(p.Results.save_name);
out_dir = char(p.Results.out_dir);


% Normalise input to a cell array for plotting
if iscell(ice_history)
    histories = ice_history;
else
    histories = {ice_history};
end

n_hist = numel(histories);

if n_hist == 0
    error('No ice histories supplied.');
end

for h = 1:n_hist
    check_ice_history(histories{h});
end


% Work out time scaling across all histories
max_time = 0;
for h = 1:n_hist
    max_time = max(max_time,max(histories{h}.time));
end

[time_scale,time_label] = get_time_scale(max_time);


% Multi-history comparison plot
if n_hist > 1

    out = plot_multiple_histories(histories,time_scale,time_label, ...
        sample_elevation_m,title_text,save_name,out_dir);

    return

end


% Single-history detailed plot
hist = histories{1};

% Build or retrieve cover-history fields if possible
cover_history = [];

if has_cover_fields(hist)

    cover_history = history_to_cover_struct(hist);

elseif ~isempty(sample_elevation_m)

    cover_history = ice_surface_to_sample_cover(hist,sample_elevation_m);

end

has_cover = ~isempty(cover_history);


% Decide number of panels
n_panels = 1;

if has_cover && show_cover
    n_panels = n_panels + 1;
end

if has_cover && show_exposure
    n_panels = n_panels + 1;
end


% Create figure
fig = figure('Name','Ice-surface history','Color','w');

ax = gobjects(1,n_panels);

for a = 1:n_panels
    ax(a) = subplot(n_panels,1,a);
end


% Panel 1: ice-surface elevation
axes(ax(1));
hold(ax(1),'on');

time = hist.time ./ time_scale;

plot(ax(1),time,hist.ice_surface_m,'k-','LineWidth',1.5);

if ~isempty(sample_elevation_m)

    sample_elevation_m = sample_elevation_m(:)';

    for s = 1:numel(sample_elevation_m)
        plot(ax(1),[0 max_time./time_scale], ...
            [sample_elevation_m(s) sample_elevation_m(s)], ...
            '--','LineWidth',0.8);
    end

end

grid(ax(1),'on');
box(ax(1),'on');

xlim(ax(1),[0 max_time./time_scale]);

ylabel(ax(1),'Ice surface elevation (m)');

if isempty(title_text)
    title(ax(1),get_history_label(hist),'Interpreter','none');
else
    title(ax(1),title_text,'Interpreter','none');
end

if n_panels > 1
    ax(1).XTickLabel = [];
else
    xlabel(ax(1),time_label);
end


% Panel 2: sample-specific cover depth
panel_idx = 2;

if has_cover && show_cover

    axes(ax(panel_idx));
    hold(ax(panel_idx),'on');

    t_mid = cover_history.time_mid ./ time_scale;

    cover_depth_m = cover_history.cover_depth_interval_m;

    for s = 1:size(cover_depth_m,1)
        stairs(ax(panel_idx),t_mid,cover_depth_m(s,:), ...
            'LineWidth',1.0);
    end

    grid(ax(panel_idx),'on');
    box(ax(panel_idx),'on');

    xlim(ax(panel_idx),[0 max_time./time_scale]);

    ylabel(ax(panel_idx),'Cover depth (m)');

    if panel_idx < n_panels
        ax(panel_idx).XTickLabel = [];
    else
        xlabel(ax(panel_idx),time_label);
    end

    panel_idx = panel_idx + 1;

end


% Panel 3: exposure/burial state
if has_cover && show_exposure

    axes(ax(panel_idx));

    EB = cover_history.exposure_interval_logical;

    % Plot present to oldest to match increasing time before present on x
    imagesc(ax(panel_idx),[0 max_time./time_scale],[1 size(EB,1)],fliplr(EB));

    colormap(ax(panel_idx),[0.40,0.66,0.81; 0.847,0.371,0.0078]); % buried, exposed
    caxis(ax(panel_idx),[0 1]);

    set(ax(panel_idx),'YDir','normal');
    box(ax(panel_idx),'on');

    ylabel(ax(panel_idx),'Sample');

    if ~isempty(sample_labels)

        sample_labels = cellstr(sample_labels);

        if numel(sample_labels) == size(EB,1)
            ax(panel_idx).YTick = 1:size(EB,1);
            ax(panel_idx).YTickLabel = sample_labels;
        end

    elseif isfield(cover_history,'sample_names') && ~isempty(cover_history.sample_names)

        sample_names = cellstr(cover_history.sample_names);

        if numel(sample_names) == size(EB,1)
            ax(panel_idx).YTick = 1:size(EB,1);
            ax(panel_idx).YTickLabel = sample_names;
        end

    else

        ax(panel_idx).YTick = 1:size(EB,1);

    end

    xlabel(ax(panel_idx),time_label);

end


% Link all x axes so panels align exactly
linkaxes(ax,'x');

% Store outputs
out = struct();
out.fig = fig;
out.ax = ax;
out.time_scale = time_scale;
out.time_label = time_label;
out.cover_history = cover_history;

% Save figure if requested
if ~isempty(save_name)

    if ~exist(out_dir,'dir')
        mkdir(out_dir);
    end

    out.filepath = fullfile(out_dir,[save_name '_iceSurfaceHistory.png']);
    saveas(fig,out.filepath);

else

    out.filepath = '';

end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function check_ice_history(hist)

    if ~isstruct(hist)
        error('Each ice history must be a structure.');
    end

    required_fields = {'time','interval_time','ice_surface_m'};

    for f = 1:numel(required_fields)
        if ~isfield(hist,required_fields{f})
            error('ice_history is missing required field "%s".',required_fields{f});
        end
    end

end


function [time_scale,time_label] = get_time_scale(max_time)

    if max_time > 1000000
        time_scale = 1000000;
        time_label = 'Time (Ma)';
    elseif max_time > 1000
        time_scale = 1000;
        time_label = 'Time (ka)';
    else
        time_scale = 1;
        time_label = 'Time (years)';
    end

end


function tf = has_cover_fields(hist)

    tf = isfield(hist,'cover_depth_interval_m') && ...
         isfield(hist,'exposure_interval_logical');

end


function cover_history = history_to_cover_struct(hist)

    cover_history = struct();

    cover_history.time = hist.time;
    cover_history.interval_time = hist.interval_time;

    if isfield(hist,'time_mid')
        cover_history.time_mid = hist.time_mid;
    else
        cover_history.time_mid = hist.time(1:end-1) - hist.interval_time(1:end-1)./2;
    end

    if isfield(hist,'cover_depth_m')
        cover_history.cover_depth_m = hist.cover_depth_m;
    end

    cover_history.cover_depth_interval_m = hist.cover_depth_interval_m;
    cover_history.cover_depth_interval_cm = hist.cover_depth_interval_cm;
    cover_history.exposure_interval_logical = hist.exposure_interval_logical;

    if isfield(hist,'sample_elevation_m')
        cover_history.sample_elevation_m = hist.sample_elevation_m;
    end

    if isfield(hist,'sample_names')
        cover_history.sample_names = hist.sample_names;
    end

end


function label = get_history_label(hist)

    if isfield(hist,'short_name') && ~isempty(hist.short_name)
        label = char(hist.short_name);
    elseif isfield(hist,'name') && ~isempty(hist.name)
        label = char(hist.name);
    elseif isfield(hist,'mode') && ~isempty(hist.mode)
        label = char(hist.mode);
    else
        label = 'Ice-surface history';
    end

end


function out = plot_multiple_histories(histories,time_scale,time_label, ...
    sample_elevation_m,title_text,save_name,out_dir)

    max_time = 0;

    for h = 1:numel(histories)
        max_time = max(max_time,max(histories{h}.time));
    end

    fig = figure('Name','Ice-surface history comparison','Color','w');
    ax = axes(fig);
    hold(ax,'on');

    labels = cell(1,numel(histories));

    for h = 1:numel(histories)

        hist = histories{h};

        plot(ax,hist.time./time_scale,hist.ice_surface_m, ...
            'LineWidth',1.5);

        labels{h} = get_history_label(hist);

    end

    if ~isempty(sample_elevation_m)

        sample_elevation_m = sample_elevation_m(:)';

        for s = 1:numel(sample_elevation_m)
            plot(ax,[0 max_time./time_scale], ...
                [sample_elevation_m(s) sample_elevation_m(s)], ...
                'k--','LineWidth',0.8,'HandleVisibility','off');
        end

    end

    xlim(ax,[0 max_time./time_scale]);
    grid(ax,'on');
    box(ax,'on');

    xlabel(ax,time_label);
    ylabel(ax,'Ice surface elevation (m)');

    if isempty(title_text)
        title(ax,'Ice-surface history comparison','Interpreter','none');
    else
        title(ax,title_text,'Interpreter','none');
    end

    legend(ax,labels,'Location','best','Interpreter','none');

    out = struct();
    out.fig = fig;
    out.ax = ax;
    out.time_scale = time_scale;
    out.time_label = time_label;

    if ~isempty(save_name)

        if ~exist(out_dir,'dir')
            mkdir(out_dir);
        end

        out.filepath = fullfile(out_dir,[save_name '_iceSurfaceHistory.png']);
        saveas(fig,out.filepath);

    else

        out.filepath = '';

    end

end
