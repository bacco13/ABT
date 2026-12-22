% Three equal-width rib centres; compare with multi_rib_forces_match_independent_treadsim_row_passages.
% Run: octave --quiet tests/reference/treadsim_multirib_cases.m
addpath(fileparts(mfilename('fullpath')));
Fz=3000;a=.1;width=.16;cp=2.25e6;mu0=1;amu=.03;Vr=30;Vsx=-2.4;Vsy=1.5;ym=.015;cs=.012;cc=-.36;ymeff=.012;epsyprime=.25;y0=.003;n=30;nrow=3;omega=100;factor=.8*sin(.03);
Fx=0;Fy=0;raw=0;
for i=0:nrow-1
 y=(i+.5-nrow/2)*(width/nrow);
 [fx,fy,mz,mzp]=treadsim_oracle(Fz/nrow,a,cp/nrow,mu0,amu,Vr,Vsx+y*omega*factor,Vsy,ym,cs,cc,ymeff+y,0,0,n);
 fprintf('row y=%+.12f Fx=%.12f Fy=%.12f raw_Mz=%.12f\n',y,fx,fy,mz);
 Fx+=fx;Fy+=fy;raw+=mz;
end
fprintf('total Fx=%.14f Fy=%.14f Mz=%.14f Mzprime=%.14f\n',Fx,Fy,raw-y0*Fx,raw+Fx*ymeff*epsyprime);
