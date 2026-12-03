% Derived from Stressinverse/Programs_MATLAB/plot_stress.m for Figure 9.
%
% Figure09_StressInversion_Final.m draws 36 small tiles into one figure, so the
% plotting helpers must draw into the CURRENT axes and must not write a file.
% The published run used helpers of this name that are not on this machine, so
% these are reconstructed from the stock versions by the minimal edits listed
% below. The signature is unchanged, including the now-unused PLOT_FILE
% argument, so Figure 9's calls work as written.
%
% Edits from the stock version:
%%   * renamed the function
%%   * removed the trailing saveas(gcf,...)
%%   * suppressed the sigma 1/2/3 legend (the caller draws one shared legend)
%%   * restyled markers to match MyPng/Figure9StressInversion_Final.png:
%%     black sigma markers at MarkerSize 7, pale P/T axes via plot_P_T_axes_v2
%%   * replaced `h = figure; hold on; title(...)` with a bare `hold on`
%%     (the `h` handle it created was never used again)

%*************************************************************************%
%                                                                         %
%  function PLOT_STRESS                                                   %
%                                                                         %
%  plot of the optimum stess orientation                                  %
%                                                                         %
%  input: stress tensor                                                   %
%         focal mechanisms (for plotting the P/T axes)                    %
%                                                                         %
%*************************************************************************%
function plot_stress_no_figurev2(tau,strike,dip,rake,plot_file,xmax)
% XMAX (optional) is the right-hand x limit. It defaults to 1.70, which is the
% stock value: the stock helper reserved that strip for the sigma 1/2/3 legend.
% This version suppresses that legend, so the strip is dead space -- the focal
% sphere only spans -1 to 1, and with `axis equal` the extra 0.65 shrinks every
% circle to 73% of the tile width. Callers that draw their own legend can pass
% 1.05 for a square, full-bleed plot box. Existing callers are unaffected.
if nargin < 6 || isempty(xmax), xmax = 1.70; end

[direction_sigma_1 direction_sigma_2 direction_sigma_3] = azimuth_plunge(tau);

azimuth_sigma_1 = direction_sigma_1(1); plunge_sigma_1 = direction_sigma_1(2); 
azimuth_sigma_2 = direction_sigma_2(1); plunge_sigma_2 = direction_sigma_2(2); 
azimuth_sigma_3 = direction_sigma_3(1); plunge_sigma_3 = direction_sigma_3(2); 

theta_sigma_1 = 90-plunge_sigma_1;
theta_sigma_2 = 90-plunge_sigma_2;
theta_sigma_3 = 90-plunge_sigma_3;

%--------------------------------------------------------------------------
% plotting the stress directions in the focal sphere
%--------------------------------------------------------------------------
% figure/title removed: the caller owns the figure and sets its own title
hold on;
axis off; axis equal; axis([-1.05 xmax -1.05 1.05]);

%--------------------------------------------------------------------------
% projection into the lower hemisphere
projection_1 = 1; projection_2 = 1; projection_3 = 1;

%--------------------------------------------------------------------------
%  zenithal equal-area projection

radius_sigma_1 = projection_1*sin(theta_sigma_1*pi/360.);
radius_sigma_2 = projection_2*sin(theta_sigma_2*pi/360.);
radius_sigma_3 = projection_3*sin(theta_sigma_3*pi/360.);

x_sigma_1 = sqrt(2.)*radius_sigma_1*cos(azimuth_sigma_1*pi/180.);
y_sigma_1 = sqrt(2.)*radius_sigma_1*sin(azimuth_sigma_1*pi/180.);

x_sigma_2 = sqrt(2.)*radius_sigma_2*cos(azimuth_sigma_2*pi/180.);
y_sigma_2 = sqrt(2.)*radius_sigma_2*sin(azimuth_sigma_2*pi/180.);

x_sigma_3 = sqrt(2.)*radius_sigma_3*cos(azimuth_sigma_3*pi/180.);
y_sigma_3 = sqrt(2.)*radius_sigma_3*sin(azimuth_sigma_3*pi/180.);

plot(y_sigma_1,x_sigma_1,'ko','MarkerSize',10,'LineWidth',2.6);	% sigma_1
plot(y_sigma_2,x_sigma_2,'kx','MarkerSize',10,'LineWidth',2.6);	% sigma_2
plot(y_sigma_3,x_sigma_3,'k+','MarkerSize',10,'LineWidth',2.6);	% sigma_3

%--------------------------------------------------------------------------
% P/T axes
%--------------------------------------------------------------------------
plot_P_T_axes_v2(strike,dip,rake)

%--------------------------------------------------------------------------
% boundary circle and the centre of the circle
%--------------------------------------------------------------------------
fi=0:0.1:360;				
plot(cos(fi*pi/180.),sin(fi*pi/180.),'k','LineWidth',1.8)
plot(0,0,'k+','MarkerSize',5,'LineWidth',1.2);

plot(y_sigma_1,x_sigma_1,'ko','MarkerSize',10,'LineWidth',2.6);	% sigma_1
plot(y_sigma_2,x_sigma_2,'kx','MarkerSize',10,'LineWidth',2.6);	% sigma_2
plot(y_sigma_3,x_sigma_3,'k+','MarkerSize',10,'LineWidth',2.6);	% sigma_3

%--------------------------------------------------------------------------
% legend
%--------------------------------------------------------------------------
% legend suppressed: unreadable at Figure 9 tile size, re-enable if wanted
% hleg = legend('sigma 1','sigma 2','sigma 3');
%[legend_h,object_h,plot_h,text_strings] = legend('sigma 1  ','sigma 2  ','sigma 3  ');

% set(hleg,'Location','SouthEast','FontSize',14)


%--------------------------------------------------------------------------
% saving the plot
%--------------------------------------------------------------------------
% saveas removed: the caller owns the figure
% saveas(gcf,plot_file,'png');

end

