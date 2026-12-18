function render_animation(As, names, outBase, fps)
%RENDER_ANIMATION Side-by-side MP4 + GIF of temperature (mold and casting) with the
%   solidification state of the casting, for one or more schedules.
%   As : cell array of structs from animate_run; names : panel titles.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
if nargin < 4, fps = 10; end
n = numel(As); nF = min(cellfun(@(a) numel(a.t), As));
f = figure('Visible','off','Units','pixels','Position',[50 50 640*n 520],'Color','w');
v = VideoWriter([outBase '.mp4'], 'MPEG-4'); v.FrameRate = fps; v.Quality = 95; open(v);
gif = [outBase '.gif'];
cmT = turbo(256);
for k = 1:nF
    clf(f);
    for p = 1:n
        a = As{p}; X = 1e3*a.X; Y = 1e3*a.Y;
        ax1 = subplot(2, n, p);
        Tk = double(a.T(:,:,k)); imagesc(X(1,:), Y(:,1), Tk, 'AlphaData', ~isnan(Tk));
        set(ax1,'YDir','normal'); axis(ax1,'equal','tight'); clim(ax1,[25 700]); colormap(ax1, cmT);
        cb = colorbar(ax1); cb.Label.String = 'T (°C)';
        title(ax1, sprintf('%s   t = %+.0f s', names{p}, a.t(k)), 'FontSize', 11);
        hold(ax1,'on'); contour(ax1, X, Y, double(a.mat==1), [0.5 0.5], 'k-', 'LineWidth', 0.8);
        ax2 = subplot(2, n, n + p);
        fl = double(a.fl(:,:,k)); fl(a.mat~=1) = NaN;
        imagesc(X(1,:), Y(:,1), 1 - fl, 'AlphaData', ~isnan(fl)); set(ax2,'YDir','normal');
        axis(ax2,'equal'); xlim(ax2,[-2 122]); ylim(ax2,[-2 57]); clim(ax2,[0 1]); colormap(ax2, parula);
        cb2 = colorbar(ax2); cb2.Label.String = 'solid fraction';
        if a.t(k) < 0, title(ax2, 'die open: pre-pour conditioning', 'FontSize', 10);
        else, title(ax2, sprintf('solid %.0f %% of casting', 100*mean(1 - fl(a.mat==1),'omitnan')), 'FontSize', 10); end
        xlabel(ax2, 'x (mm)');
    end
    drawnow;
    fr = getframe(f); writeVideo(v, fr);
    [im, map] = rgb2ind(frame2im(fr), 128);
    if k == 1, imwrite(im, map, gif, 'gif', 'LoopCount', Inf, 'DelayTime', 1/fps);
    else, imwrite(im, map, gif, 'gif', 'WriteMode', 'append', 'DelayTime', 1/fps); end
end
close(v); close(f);
end
