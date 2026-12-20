function plot_results(out,G,w0,H,b,K,examples)
%PLOT_RESULTS Частотные характеристики и переходные процессы. Строки examples содержат [b1 b2].
% В первой строке задан номинал, в следующих четырёх — углы диапазона.
% Рисунки сохраняются в PNG с разрешением 300 dpi и размером 16,8 × 7,5 см.
if ~isfolder(out)
    mkdir(out);
end
G = ss(G);
K = ss(K);
blue = [0.02 0.28 0.55];
red = [0.77 0.22 0.09];
grey = [0.33 0.36 0.40];
sz = [16.8 7.5];
fig = figure('Visible','off','Color','w','Units','centimeters', ...
    'Position',[1 1 sz],'PaperUnits','centimeters','PaperSize',sz, ...
    'PaperPositionMode','manual','PaperPosition',[0 0 sz], ...
    'InvertHardcopy','off','MenuBar','none','ToolBar','none');
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>

% 1. Положение максимума известно из расчёта нормы, а не с сетки АЧХ.
ax = newAxes(fig,'\omega, рад/с','|G(j\omega)|');
w = linspace(0,ceil(3*w0),1601);
mag = abs(squeeze(freqresp(G,w)));
plot(ax,w,mag(:),'Color',blue,'LineWidth',1.65);
plot(ax,[0 w0 w0],[H H 0],'--','Color',grey,'LineWidth',0.85);
plot(ax,w0,H,'o','MarkerSize',5.5,'Color',red,'MarkerFaceColor',red);
note = sprintf('(%s рад/с,  %s)',decimal(w0,4),decimal(H,6));
text(ax,w0+0.045*w(end),H,note,'FontName','DejaVu Sans','FontSize',10, ...
    'VerticalAlignment','middle','Interpreter','none');
xlim(ax,[0 w(end)]);
ylim(ax,[0 1.16*H]);
savePlot(fig,ax,out,1);

% 2. Предельное отношение амплитуд 0,02 / 0,1 задано только до 0,5 рад/с.
ax = newAxes(fig,'\omega, рад/с','Амплитуда, дБ');
w = logspace(-2,2,1601);
Td = (b./(b+1i*w)).^2;
Sd = 1-Td;
set(ax,'XScale','log','XTick',[0.01 0.1 0.5 1 10 100]);
p1 = plot(ax,w,20*log10(abs(Sd)),'Color',blue,'LineWidth',1.55);
p2 = plot(ax,w,20*log10(abs(Td)),'--','Color',red,'LineWidth',1.55);
bound = 20*log10(0.02/0.1);
p3 = plot(ax,[w(1) 0.5],[bound bound],'-.','Color',grey,'LineWidth',1.5);
plot(ax,[0.5 0.5],[-60 bound],':','Color',grey,'LineWidth',1.0);
plot(ax,0.5,bound,'o','MarkerSize',4,'Color',grey,'MarkerFaceColor',grey);
xlim(ax,[w(1) w(end)]);
ylim(ax,[-60 10]);
placeLegend(ax,[p1 p2 p3],{'|S_{д}|','|T_{д}|','Ограничение −14 дБ'},3);
savePlot(fig,ax,out,2);

% 3. Знаменатель объекта при вариации числителя остаётся неизменным.
% Отдельно показана точная верхняя граница. Её даёт пара (7,8; 7).
ax = newAxes(fig,'\omega, рад/с','Амплитуда, дБ');
w = logspace(-1,log10(30),1001);
s = 1i*w;
set(ax,'XScale','log','XTick',[0.1 0.3 1 3 10 30]);
for b1 = linspace(4.8,7.8,6)
    for b2 = linspace(7,11.5,7)
        delta = ((b1-6)*s+(b2-10))./(6*s+10);
        if any(abs(delta)>1e-12)
            family = plot(ax,w,20*log10(abs(delta)), ...
                'Color',[0.64 0.72 0.80],'LineWidth',0.65);
        end
    end
end
envelope = plot(ax,w,20*log10(0.3)*ones(size(w)),'--', ...
    'Color',red,'LineWidth',1.5);
weight = plot(ax,w,20*log10(abs((1+s/b).^2)), ...
    'Color',blue,'LineWidth',1.65);
xlim(ax,[w(1) w(end)]);
ylim(ax,[-60 25]);
placeLegend(ax,[family envelope weight],{'|\Delta|','Верхняя граница','|W_2|'},3);
savePlot(fig,ax,out,3);

% 4–6. Каждое воздействие подаётся отдельно. Проверяем внутреннюю
% устойчивость в пространстве состояний до каких-либо сокращений.
ty = linspace(0,2.5,2501).';
ta = linspace(0,40,4001).';
tp = linspace(0,3,3001).';
fa = 0.1*sin(0.5*ta);
n = size(examples,1);
m = min(5,n);
y = nan(numel(ty),n);
ea = nan(numel(ta),m);
ep = nan(numel(tp),m);
names = cell(1,n);
for k = 1:n
    pair = examples(k,:);
    names{k} = sprintf('(%s; %s)',decimal(pair(1),2),decimal(pair(2),2));
    if k==1
        Gi = G;
        names{k} = ['Номинал ' names{k}];
    else
        Gi = ss(tf(pair,conv([1 5],[1 4 30])));
    end
    try
        L = Gi*K;
        T = feedback(L,1);
        if ~isstable(T)
            warning('variant1:Unstable','Модель %s неустойчива.',names{k});
            continue
        end
        y(:,k) = step(0.5*T,ty);
        if k<=m
            S = feedback(1,L);
            % feedback(Gi,K) реализует Gi*S без второй копии объекта.
            ea(:,k) = lsim(-feedback(Gi,K),fa,ta);
            ep(:,k) = step(-0.5*S,tp);
        end
    catch err
        warning('variant1:Simulation','Модель %s. %s',names{k},err.message);
    end
end

ax = newAxes(fig,'t, с','y(t)');
patch(ax,[0 2.5 2.5 0],[0.475 0.475 0.525 0.525], ...
    [0.87 0.94 0.89],'EdgeColor','none');
for v = [0.475 0.525]
    yline(ax,v,'--','Color',[0.31 0.51 0.38],'LineWidth',0.8);
end
xline(ax,1,':','Color',grey,'LineWidth',1.1);
plotFamily(ax,ty,y,names);
savePlot(fig,ax,out,4);

ax = newAxes(fig,'t, с','10^3 e_{f_a}(t)');
yline(ax,0,':','Color',grey);
plotFamily(ax,ta,1000*ea,names(1:m));
savePlot(fig,ax,out,5);

ax = newAxes(fig,'t, с','e_{f_p}(t)');
yline(ax,0,':','Color',grey);
plotFamily(ax,tp,ep,names(1:m));
savePlot(fig,ax,out,6);
end

function ax = newAxes(fig,xname,yname)
clf(fig);
ax = axes('Parent',fig,'Units','normalized','Position',[0.13 0.22 0.83 0.72], ...
    'FontName','DejaVu Sans','FontSize',9.5,'Color','w','Box','on', ...
    'GridColor',[0.35 0.39 0.43],'GridAlpha',0.23,'TickDir','out');
hold(ax,'on');
grid(ax,'on');
xlabel(ax,xname,'Interpreter','tex','FontSize',10.5);
ylabel(ax,yname,'Interpreter','tex','FontSize',10.5);
end

function plotFamily(ax,t,data,names)
colors = [0.02 0.22 0.48; 0.78 0.23 0.06; 0.07 0.53 0.37; ...
          0.53 0.28 0.67; 0.72 0.46 0.03; 0.03 0.53 0.68];
styles = {'-','--','-.','--',':','-'};
valid = all(isfinite(data),1);
idx = find(valid);
xlim(ax,[t(1) t(end)]);
if isempty(idx)
    text(ax,0.5,0.5,'Нет устойчивых реализаций для построения', ...
        'Units','normalized','HorizontalAlignment','center','FontSize',10);
    return
end
% Номинал наносится последним, чтобы он оставался виден при наложении.
p = gobjects(1,numel(idx));
for j = numel(idx):-1:1
    k = idx(j);
    c = 1+mod(k-1,size(colors,1));
    p(j) = plot(ax,t,data(:,k),'LineStyle',styles{c},'Color',colors(c,:), ...
        'LineWidth',1.2+0.45*(k==1));
end
placeLegend(ax,p,names(valid),3);
if any(~valid)
    text(ax,0.99,0.04,sprintf('Пропущено моделей: %d',sum(~valid)), ...
        'Units','normalized','HorizontalAlignment','right', ...
        'BackgroundColor','w','FontSize',8,'Margin',1);
end
end

function placeLegend(ax,p,labels,ncols)
lg = legend(ax,p,labels,'Location','northoutside','Box','off', ...
    'FontName','DejaVu Sans','FontSize',9,'NumColumns',min(ncols,numel(p)), ...
    'Interpreter','tex','AutoUpdate','off');
if isprop(lg,'ItemTokenSize'), lg.ItemTokenSize = [20 10]; end
lg.Units = 'normalized';
drawnow;
pos = lg.Position;
bottom = 0.995-pos(4);
lg.Position = [(1-pos(3))/2 bottom pos(3:4)];
ax.Position = [0.13 0.22 0.83 bottom-0.27];
end

function savePlot(fig,ax,out,index)
% На линейных шкалах сохраняем автоматический порядок величины MATLAB.
drawnow;
if strcmp(ax.XScale,'log')
    xticklabels(ax,arrayfun(@(x) decimal(x,2),xticks(ax),'UniformOutput',false));
else
    xticklabels(ax,strrep(xticklabels(ax),'.',','));
end
yticklabels(ax,strrep(yticklabels(ax),'.',','));
drawnow;
print(fig,fullfile(out,sprintf('fig%d.png',index)),'-dpng','-r300');
end

function str = decimal(x,places)
str = sprintf('%.*f',places,x);
str = regexprep(str,'\.?0+$','');
str = strrep(str,'.',',');
end
