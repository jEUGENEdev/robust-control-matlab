function R = check_family(K,pairs,D,wa)
% Параметры на границе взяты по предельным амплитудам 0.1 и 0.5.
% Для ступени задаём коридор относительно 0.5, не относительно dcgain(T).
t = (0:0.001:20)';
r = 0.5;
M = nan(size(pairs,1),9);
for j = 1:size(pairs,1)
    g = ss(tf(pairs(j,:),D));
    loop = g*K;
    T = feedback(loop,1);
    S = feedback(ss(1),loop);
    M(j,1) = max(real(pole(T)));
    if M(j,1)>=0, continue, end
    y = step(r*T,t);
    yinf = r*dcgain(T);
    er = r*abs(dcgain(S));
    ep = 0.5*abs(dcgain(S));
    ea = 0.1*abs(reshape(freqresp(g*S,wa),[],1));
    [maxEa,idx] = max(ea);
    last = find(abs(y-r)>0.05*r,1,'last');
    ts = 0;
    if abs(yinf-r)>0.05*r || isequal(last,numel(t))
        ts = inf;
    elseif ~isempty(last)
        ts = t(last+1);
    end
    os = 100*max(0,max(y)-yinf)/max(abs(yinf),eps);
    M(j,2:end) = [ts os er maxEa wa(idx) ep y(1001) yinf];
end
R = array2table([pairs M],'VariableNames',{'b1','b2','rightmost','t5_s',...
    'overshoot_pct','er_inf','ea_max','omega_a','ep_inf','y_1s','y_inf'});
R.stable = R.rightmost<0;
% Это численные допуски для таблицы, а не замена требований варианта.
R.t_ok = R.stable & R.t5_s<1;
R.sigma_ok = R.stable & R.overshoot_pct<1e-7;
R.r_ok = R.stable & R.er_inf<1e-9;
R.a_ok = R.stable & R.ea_max<0.02;
R.p_ok = R.stable & R.ep_inf<0.1;
end
