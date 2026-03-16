function plot_Ez_field(Ez, time, TimeDuration, i0, i1, j0, j1)
%PLOT_EZ_FIELD  Render a snapshot of the Ez field with TF/SF boundary box.
%
%   Inputs:
%     Ez           - 2-D Ez field matrix at current time step
%     time         - Current half-step index
%     TimeDuration - Total number of steps (for title)
%     i0, i1       - Horizontal TF/SF boundary indices
%     j0, j1       - Vertical TF/SF boundary indices

pcolor(Ez);
shading interp;
caxis([-1 1]);
axis image;
colorbar;
colormap('jet');
title([num2str(time - 0.5), 'th step of E_{z}(x,y) / (Total Steps) ', ...
       num2str(TimeDuration)], ...
      'FontSize', 18, 'FontName', 'Arial', 'FontWeight', 'Bold');
xlabel('x, [step]', 'FontSize', 18, 'FontName', 'Arial', 'FontWeight', 'Bold');
ylabel('y, [step]', 'FontSize', 18, 'FontName', 'Arial', 'FontWeight', 'Bold');
hold on;
line([i0, i1], [j0, j0], 'Color', 'k');
line([i0, i1], [j1, j1], 'Color', 'k');
line([i1, i1], [j0, j1], 'Color', 'k');
line([i0, i0], [j0, j1], 'Color', 'k');
hold off;
drawnow;
end
