clear all; 
close all;


a=4.0479; % Al

CS=crystalSymmetry('cubic',[a,a,a]); 
SS=specimenSymmetry('triclinic');

h=[1 2 2 3 2 4 4 3];
k=[1 0 2 1 2 0 2 3];
l=[1 0 0 1 2 0 0 1];

x_pos=2*a./sqrt(h.^2+k.^2+l.^2);
y_pos=7*ones(1,length(x_pos));
texto={'111' '200' '220' '311' '222' '400' '420' '331' };
%text(x_pos,y_pos,texto,'Rotation',90)


%% Datos experimentales Nuevos - Genero textura
filename='Exp\ODF.mat';
load(filename);

ker=deLaValleePoussinKernel('HALFWIDTH',5*degree);

pesos=ODF(:,4); 
ori = orientation.byEuler(ODF(:,1),ODF(:,2),ODF(:,3),CS,SS,'Bunge'); clear ODF;

% pesos=1; 
% ori = orientation.byEuler(0,0,0,CS,SS,'Bunge'); clear ODF;

% the model odf
odf = unimodalODF(ori,'weights',pesos,'halfwidth',5*degree);

% lets plot some pole figures
figure(2)
h = [Miller(1,1,1,CS),Miller(2,0,0,CS),Miller(2,2,0,CS)];
plotPDF(odf,h,'antipodal','silent')

% Puntos donde se realizo la medicion del Cu
phi=BB(:,1) ; beta=BB(:,2);
v_exp=vector3d.byPolar(phi,beta);

figure(2); hold on;
id_point={};
for ii=1:length(v_exp)
    id_point=[id_point, num2str(ii)];
end
plot(v_exp,'MarkerEdgeColor','k','MarkerFaceColor','w','Marker','s','label',id_point,'antipodal'); hold off;


%% Calculo de seccion eficaz elastica-coherente
 step_d=0.005; lambda_t_min=1; lambda_t_max=6;
 filename='Al_lattice.txt';
 tau=0.02; % en Amstrong 
 uhkl=0.02;
 inst_resol=[lambda_t_min 0.01 0.01; 2.5 0.01 0.01; lambda_t_max 0.01 0.01];

[lambda_teor,sigma_teor,m_Y_mat,ind_x,CL,ind_CL]=cross_el_coh(odf,v_exp,filename,lambda_t_min,lambda_t_max,step_d,inst_resol);

figure(77);
plot(lambda_teor, sigma_teor); 
n_columnas = size(sigma_teor, 2); etiquetas = arrayfun(@(x) num2str(x), 1:n_columnas, 'UniformOutput', false);
legend(etiquetas); xlabel('Neutron Wavelength (A)'); ylabel('\sigma_{el,coh} per lattice (barns)')
text(x_pos, y_pos, texto, 'Rotation', 90);


