function verify_model()
% Проверки выполняются в MATLAB. Таблица результатов сохраняется до проверки LMI.
result = run_model();
out = fullfile(fileparts(mfilename('fullpath')),'results');
R = result.R;
ok = [R.stable R.t_ok R.sigma_ok R.r_ok R.a_ok R.p_ok];
info = struct('release',version('-release'),'H',result.H,'w0',result.w0,...
    'epsilon',result.epsilon,'solver',result.solver,'gamma',result.gamma,...
    'gMeasured',result.gMeasured,'bound',result.bound,'num',result.num,...
    'den',result.den,'modelCount',height(R),'passed',sum(ok,1),...
    'failed',sum(~ok,1),'allPassed',nnz(all(ok,2)),'nominal',table2struct(R(1,:)),...
    'examples',table2struct(R(1:6,:)));
text = jsonencode(info,'PrettyPrint',true);
fid = fopen(fullfile(out,'summary.json'),'w','n','UTF-8');
assert(fid>=0,'Cannot write summary.json');
fprintf(fid,'%s\n',text);
fclose(fid);
disp(text)
assert(~strcmp(result.solver,'K0'),'LMI failed: %s',result.logText);
assert(isfinite(result.gMeasured) && result.gMeasured>=sqrt(2)-1e-4);
assert(all(R.stable) && result.bound<1,'Check the robust stability test.');
assert(abs(result.H-0.21697)<1e-5 && abs(result.w0-5.03504)<1e-4);
for k = 1:6
    m = imfinfo(fullfile(out,sprintf('fig%d.png',k)));
    assert(m.Width>1000 && m.Height>500,'Small or missing plot.');
end
end
