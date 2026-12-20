function result = run_model()
% Робастное управление. Частотный анализ, синтез LMI и проверка семейства моделей.
base = fileparts(mfilename('fullpath'));
out = fullfile(base,'results');
if ~isfolder(out), mkdir(out); end
D = conv([1 5],[1 4 30]);
G = ss(tf([6 10],D));
assert(isstable(G),'У объекта есть неустойчивый полюс.');

%% 1. Норма Харди. x = omega^2, F(x) = |G(j omega)|^2
N2 = [36 100];
D2 = conv([1 25],[1 -44 900]);
dF = N2(1)*D2 - conv(N2,polyder(D2));
x = roots(dF);
x = [0; real(x(abs(imag(x)) < 1e-9 & real(x) >= 0))];
[H2peak,i] = max(polyval(N2,x)./polyval(D2,x)); % на бесконечности предел 0
H = sqrt(H2peak);
w0 = sqrt(x(i));
[Hcheck,wCheck] = norm(G,inf,1e-9);
assert(abs(H-Hcheck)<1e-6 && abs(H-abs(evalfr(G,1i*w0)))<1e-9);
fprintf('||G||_inf = %.9f, частота %.8f рад/с. Контроль norm: %.9f, %.8f рад/с.\n', ...
    H,w0,Hcheck,wCheck);

%% 2. Желаемые характеристики и веса
s = tf('s');
b = 10;
Td = b^2/(s+b)^2;
Sd = 1-Td;
W1 = 1/Sd;
W2 = 1/Td; % в расширенном объекте используется только правильное произведение W2*G
t5 = fzero(@(t) (1+b*t)*exp(-b*t)-0.05,[0 2]);
wa = linspace(0,0.5,1001);
assert(max(abs(freqresp(Sd,wa)),[],'all') < 0.2 && t5 < 1);
fprintf('Расчётное время регулирования в полосе 5 %%: %.6f с.\n',t5);
disp('Веса W1 и W2'); disp(W1); disp(W2);

%% 3. Неопределённость и синтез
examples = [6 10; 4.8 7; 4.8 11.5; 7.8 7; 7.8 11.5; 4.88 10.56];
[u,v] = ndgrid(linspace(4.8,7.8,11),linspace(7,11.5,11));
pairs = unique([examples;u(:) v(:)],'rows','stable');
% На концах диапазона частот квадрат модуля Delta равен квадратам
% относительных отклонений b2 и b1. Между ними он монотонен.
delta = max(abs([pairs(:,1)/6-1, pairs(:,2)/10-1]),[],2);
rho = max(delta);
assert(rho < 1 && abs(rho-0.30) < 1e-10);
% Точный регулятор для исходных весов. Сокращаются лишь устойчивые множители.
K0 = ss(tf(b^2*D,conv([1 0],conv([1 2*b],[6 10]))));
assert(isstable(feedback(G*K0,1)));
assert(norm(feedback(G*K0,1)-ss(Td),inf)<1e-6);
disp('Аналитическое решение K0'); disp(tf(K0));

% Сдвиг задаётся в обеих функциях, чтобы S_eps+T_eps=1.
eps0 = 1e-4;
q = (b-eps0)^2;
W1e = (s+b)^2/((s+eps0)*(s+2*b-eps0));
W2e = (s+b)^2/q;
P = build_plant(G,W1e,b,q);
P.InputName = {'r','u'};
P.OutputName = {'e_w','y_w','e'};
for w = [0 0.5 10 100]
    g = evalfr(G,1i*w);
    a = evalfr(W1e,1i*w);
    c = evalfr(W2e,1i*w);
    ref = [a -a*g; 0 c*g; 1 -g];
    assert(norm(evalfr(P,1i*w)-ref,'fro') < 1e-7*(1+norm(ref,'fro')));
end
Ke = ss(tf(q*D,conv([1 eps0],conv([1 2*b-eps0],[6 10]))));
target = sqrt(2);
assert(isstable(lft(P,Ke)) && abs(norm(lft(P,Ke),inf,1e-7)-target)<1e-4);
[K,solver,gamma,gMeasured,logText] = solve_lmi(P,K0);
disp(logText); disp('Регулятор для численной проверки'); disp(tf(K));
[num,den] = tfdata(tf(K),'v');
R = check_family(K,pairs,D,wa);
R0 = check_family(K0,examples,D,wa);
disp(R(1:size(examples,1),:));
writetable(R,fullfile(out,'models.csv'));
writetable(R0,fullfile(out,'reference.csv'));
stabilityBound = rho*norm(feedback(G*K,1),inf,1e-7);
fprintf('Для проверки робастной устойчивости сравните 0.3*norm(T,inf) = %.6g с единицей.\n',stabilityBound);
% Самопроверка номинала и двух случаев с нарушением требований.
assert(abs(R0.t5_s(1)-t5)<0.002 && R0.overshoot_pct(1)<1e-7);
assert(R0.t5_s(4)>1 && R0.overshoot_pct(6)>3);
assert(all(R0.stable) && all(R0.ea_max<0.02) && all(R0.ep_inf<0.1));
result = struct('H',H,'w0',w0,'G',G,'Sd',Sd,'Td',Td,'W1',W1,'W2',W2,...
    'P',P,'epsilon',eps0,'K0',K0,'K',K,'Keps',Ke,'W1eps',W1e,'W2eps',W2e,...
    'solver',solver,'gamma',gamma,'gMeasured',gMeasured,'logText',logText,...
    'num',num,'den',den,'R',R,'R0',R0,'bound',stabilityBound);
save(fullfile(out,'results.mat'),'result');
plot_results(out,G,w0,H,b,K,examples);
fprintf('Результаты записаны в %s\n',out);
end

function P = build_plant(G,W1,b,q)
% x' = A x+B u, z' = F z+H(r-Cx). Так как CB=0, производная u не нужна.
[A,B,C,D] = ssdata(G);
[F,H,J,L] = ssdata(ss(W1));
assert(abs(D)<1e-12 && abs(C*B)<1e-10);
C2 = C*(A+b*eye(size(A)))^2/q;
D2 = C*A*B/q;
Ap = [A zeros(size(A,1),size(F,1)); -H*C F];
Bp = [zeros(size(B)) B; H zeros(size(H))];
Cp = [-L*C J; C2 zeros(size(J)); -C zeros(size(J))];
Dp = [L 0; 0 D2; 1 0];
P = ss(Ap,Bp,Cp,Dp);
end

function [K,solver,gamma,measured,logText] = solve_lmi(P,K0)
% Сначала hinflmi. Для новых установок предусмотрен метод LMI.
K = K0;
solver = 'K0';
gamma = NaN;
measured = NaN;
logText = '';
for mode = 1:2
    try
        if mode == 1
            if isempty(which('hinflmi')) || isempty(which('ltisys'))
                error('Не найдены hinflmi и/или ltisys.');
            end
            [A,B,C,D] = ssdata(P);
            [g,Kold] = hinflmi(ltisys(A,B,C,D),[1 1]);
            if isempty(Kold), error('hinflmi не вернул регулятор.'); end
            if ~isempty(which('ltiss'))
                [Ak,Bk,Ck,Dk] = ltiss(Kold);
                cand = ss(Ak,Bk,Ck,Dk);
            else
                [nk,dk] = ltitf(Kold);
                cand = ss(tf(nk,dk));
            end
            method = 'hinflmi';
        else
            opts = hinfsynOptions('Method','LMI','RelTol',1e-3);
            [cand,~,g] = hinfsyn(P,1,1,opts);
            method = 'hinfsyn (LMI)';
        end
        if isempty(cand) || ~isfinite(g), error('Решатель не нашёл регулятор.'); end
        CL = lft(P,cand);
        if ~isstable(CL), error('Взвешенное замыкание неустойчиво.'); end
        test = norm(CL,inf,1e-7);
        if ~isfinite(test) || test<sqrt(2)-1e-4 || test>1.02*g+1e-5
            error('Не прошла проверка нормы замкнутой системы.');
        end
        K = cand;
        gamma = g;
        measured = test;
        solver = method;
        logText = [logText sprintf('%s: gamma = %.9g, ||CL|| = %.9g.\n',method,g,test)];
        return
    catch err
        logText = [logText sprintf('%s\n',err.message)]; %#ok<AGROW>
    end
end
warning('LMI недоступен. Проверяется только точное решение K0. См. result.logText.');
end
