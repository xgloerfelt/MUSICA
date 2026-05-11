clear all,close all

precision = 'double';
%%precision = 'float';

rep='./';

f1=fopen([rep 'residuals.bin'],'r','ieee-be');

frewind(f1);

for k=1:100000/1000

  arg = fread(f1,1,'float');
nn(k) = fread(f1,1,'int');
  arg = fread(f1,1,'float');
  
  arg = fread(f1,1,'float');
Rrho(k) = fread(f1,1,precision);
  arg = fread(f1,1,'float');

  arg = fread(f1,1,'float');
Rrhou(k) = fread(f1,1,precision);
  arg = fread(f1,1,'float');

  arg = fread(f1,1,'float');
Rrhov(k) = fread(f1,1,precision);
  arg = fread(f1,1,'float');

  arg = fread(f1,1,'float');
Rrhoe(k) = fread(f1,1,precision);
  arg = fread(f1,1,'float');

% $$$   arg = fread(f1,1,'float');
% $$$ Rrhok(k) = fread(f1,1,precision);
% $$$   arg = fread(f1,1,'float');

end

figure
plot(nn,Rrho,'k')
hold on
plot(nn,Rrhou,'r')
plot(nn,Rrhov,'b')
plot(nn,Rrhoe,'g')
%plot(nn,Rrhok,'m')
