function plot_panels(m,F,D,folder)
% Reproduce the manuscript layout. Lengths below are in inches, and all
% physical distances on the first two axes are in nm. The two population
% axes deliberately use different scales to show the suppressed y channel.

% The panels share a row index: row 1 is x-bright, row 2 is y-bright.
% Columns show the initial donor state, the field map and the acceptor
% population. All arrays are already computed. Nothing in this function
% changes the physical orientation of either ring or the propagation.

% Match the figure and paper dimensions so the vector exports and the
% 300 dpi bitmap use the same layout. Close the hidden figure on exit.
W = 17; H = 8.6;
fig = figure('Visible','off','Units','inches','Position',[0.2 0.2 W H], ...
    'Color','w','PaperUnits','inches','PaperSize',[W H], ...
    'PaperPosition',[0 0 W H],'MenuBar','none','ToolBar','none');
clean = onCleanup(@() close(fig));
% Blue-white-red diverging scale, with distinct limits for c_{ej} and C_e.
rgb = [5 48 97;33 102 172;67 147 195;146 197 222;209 229 240;247 247 247;...
       253 219 199;244 165 130;214 96 77;178 24 43;103 0 31]/255;
% An odd number of colors gives zero its own central color. Although the
% palettes match, the first column shows a signed amplitude and the second
% column shows interference between two complex electric fields.
cm = interp1(0:10,rgb,linspace(0,10,257));
letters = 'abcdef'; pol = 'xy';
for row = 1:2
    cy = (2-row)*4.30+2.22;
    % Select the same preparation for the donor symbols, contrast slice
    % and time trace. Dropping z here affects only the 2D projection.
    amp = m.D(:,row);
    xy = m.r(1:18,1:2);
    for col = 1:3
        % Convert panel dimensions to normalized figure coordinates. The map
        % has a 37 nm width and a 22 nm height, so a circle remains circular.
        offsets = [0 5.58 11.98]; left = [1.4 1.46 1.58]+offsets;
        widths = [2.53 3.70 3.10]; heights = [2.53 3.70*22/37 2.53];
        x0 = left(col); w = widths(col); h = heights(col);
        box = [x0 cy-h/2 w h]./[W H W H];
        ax = axes(fig,'Units','normalized','Position',box,'Box','on', ...
            'FontName','Arial','FontSize',16.5,'LineWidth',1.6, ...
            'TickDir','out','XColor','k','YColor','k','Layer','top');
        hold(ax,'on'); colormap(ax,cm);
        if col==1
            % Panels (a,d) use coordinates relative to the donor center.
            % The signed eigenvector components set both color and arrow sense.
            ring(ax,xy-mean(xy,1),amp,m.u(1:18,1:2),false,cm);
            set(ax,'XLim',[-3.6 3.6],'YLim',[-3.6 3.6],'XTick',[-3 0 3], ...
                'YTick',[-3 0 3],'CLim',[-.35 .35]);
            xlabel(ax,'{\itx} - {\itx}_{D} (nm)','FontSize',19);
            ylabel(ax,'{\ity} - {\ity}_{D} (nm)','FontSize',19);
            name = sprintf('Donor %c-bright excitation',pol(row));
            bh = h*.90; ticks = [-.3 0 .3];
            label = ['Initial amplitude {\itc}_{\it' pol(row) 'j}'];
        elseif col==2
            % True color image avoids rendering masked pixels as a color
            % scale endpoint in vector exports. White means undefined.
            contrast = F.contrast(:,:,row);
            masked = isnan(contrast);
            % Map [-1,0,1] to indices [1,129,257]. Index 258 is reserved for
            % masked pixels. The original F.contrast values remain unchanged.
            idx = round(128*(contrast+1))+1;
            idx(masked) = 258;
            palette = [cm;1 1 1];
            img = reshape(palette(idx(:),:),[size(idx) 3]);
            image(ax,F.x_nm([1 end]),F.y_nm([1 end]),img)
            set(ax,'YDir','normal','XLim',[-18.5 18.5],'YLim',[-11 11], ...
                'XTick',[-15 0 15],'YTick',[-10 0 10],'CLim',[-1 1]);
            % Draw the two cross sections at z=0, outer silica first.
            % For sphere radius R and center height z_c the section radius
            % is sqrt(R^2-z_c^2) if that plane intersects the sphere.
            center = m.p.sphere_center_nm;
            radii = [m.p.outer_radius_nm m.p.core_radius_nm];
            colors = [210 218 227;185 150 54]/255;
            for n = 1:2
                if radii(n)>abs(center(3))
                    rad = sqrt(radii(n)^2-center(3)^2);
                    rectangle(ax,'Position',[center(1:2)-rad 2*rad 2*rad], ...
                        'Curvature',[1 1],'FaceColor',colors(n,:),'LineWidth',1.45);
                end
            end
            if radii(2)>abs(center(3))
                text(ax,center(1),center(2),'Au','FontSize',22,'FontWeight','bold', ...
                    'HorizontalAlignment','center','VerticalAlignment','middle');
            end
            % Repeat the donor preparation at its absolute position. Open
            % acceptor markers distinguish the receiving sites from sources.
            ring(ax,xy,amp,m.u(1:18,1:2),true,cm)
            scatter(ax,m.r(19:36,1),m.r(19:36,2),56,'w','filled', ...
                'MarkerEdgeColor','k','LineWidth',1.15)
            xlabel(ax,'{\itx} (nm)','FontSize',19); ylabel(ax,'{\ity} (nm)','FontSize',19);
            name = sprintf('Field interference (%c-bright)',pol(row));
            bh = h; ticks = [-1 0 1];
            label = ['Interference contrast {\itC}_{\it' pol(row) '}({\bfr})'];
        else
            % P_A is a probability. Do not normalize by surviving population.
            % D.wave(:,1,row,env) is P_A(t) for the selected polarization.
            % Draw vacuum first and the coated particle second. Convert fs to
            % ps for the time axis. The y-bright panel spans 0 to 0.05.
            for env = 1:2
                ink = [48 54 61;222 121 8]/255;
                plot(ax,D.time_fs/1000,D.wave(:,1,row,env),'Color',ink(env,:),'LineWidth',4.2);
            end
            set(ax,'XLim',[0 20],'XTick',0:5:20,'Layer','bottom','GridAlpha',.13);
            if row==1
                set(ax,'YLim',[0 1.04],'YTick',0:.25:1);
            else
                set(ax,'YLim',[0 .05],'YTick',0:.01:.05);
            end
            ytickformat(ax,'%.2f'); grid(ax,'on');
            xlabel(ax,'Time (ps)','FontSize',19);
            ylabel(ax,'{\itP}_{A}({\itt})','FontSize',19);
            lg = legend(ax,{'No nanoparticle','Au@SiO_2'},'Location','northwest',...
                'FontSize',15,'Box','off');
            lg.ItemTokenSize = [25 12];
            name = 'Acceptor-ring population';
        end
        if col<3
            % Explicit axes keep labels on the right in both bitmap and
            % vector exports, including color scales left of the page center.
            cb = axes(fig,'Units','normalized','Position', ...
                [x0+w+.115 cy-bh/2 .119 bh]./[W H W H]);
            lim = ax.CLim;
            image(cb,[0 1],lim,reshape(cm,257,1,3))
            set(cb,'YDir','normal','YAxisLocation','right','YLim',lim, ...
                'XTick',[],'YTick',ticks,'TickDir','out','Box','on', ...
                'XColor','k','YColor','k','LineWidth',1.2,'Layer','top', ...
                'FontName','Arial','FontSize',15.6,'TickLength',[.016 .016])
            ylabel(cb,label,'FontSize',17.3)
        end
        ax.Position = box;
        % Panel letters follow reading order, (a,b,c) above (d,e,f).
        % Each heading is positioned in figure coordinates to keep the
        % titles aligned despite the different aspect ratios.
        yTitle = (2-row)*4.3+3.9;
        heading(fig,[offsets(col)+.08 yTitle-.21 .65 .42]./[W H W H],...
            ['(' letters((row-1)*3+col) ')'],21,'bold')
        heading(fig,[x0+w/2-2.34 yTitle-.21 4.68 .42]./[W H W H],name,18,'normal')
    end
end

% Finish rendering before printing all formats from the same figure.
drawnow
stem = fullfile(folder,'B850_aligned_MATLAB');
print(fig,[stem '.png'],'-dpng','-r300')
print(fig,[stem '.pdf'],'-dpdf','-painters')
print(fig,[stem '.svg'],'-dsvg','-painters')
end

function heading(fig,box,str,sz,weight)
% box is [left bottom width height] as a fraction of the canvas.
annotation(fig,'textbox',box,'String',str,'EdgeColor','none','FontName','Arial',...
    'FontSize',sz,'FontWeight',weight,'HorizontalAlignment','center',...
    'VerticalAlignment','middle','Margin',0,'Interpreter','none')
end

function ring(ax,xy,c,u,compact,cm)
% Colors always represent signed initial amplitudes, even on the maps.
% Arrows are in-plane projections of c_ej times the local dipole direction.
% The signed c_ej reverses a local arrow when negative. The factor 2
% below sets a display length in plot units. Tiny arrows are suppressed
% to keep the marker readable. This has no effect on the field sources.
sz = 175; lw = 1.2; shaft = .055;
if compact, sz = 55; lw = .95; shaft = .071; end
colors = cm(round(128*(max(-1,min(1,c/.35))+1))+1,:);
scatter(ax,xy(:,1),xy(:,2),sz,colors,'filled','MarkerEdgeColor','k','LineWidth',lw)
for j = 1:18
    v = 2*c(j)*u(j,:); len = norm(v);
    if len<.035, continue; end
    w = min(shaft,len/6); a = min(3.8*w,len*.8);
    % Define an arrow pointing along a local horizontal axis. Rotate it
    % with the unit vector v/len and its in-plane perpendicular, then
    % translate the tail to the projected pigment position.
    outline = [0 -w/2;len-a -w/2;len-a -1.65*w;len 0;len-a 1.65*w;len-a w/2;0 w/2];
    q = xy(j,:)+outline*[v;-v(2) v(1)]/len;
    patch(ax,q(:,1),q(:,2),[.08 .10 .11],'EdgeColor',[.96 .96 .96],'LineWidth',.38)
end
end
