clear all;
addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));
main_folder=dir('\\10.118.210.182\biof-nas\Anirban_Jana\20250310_lumen pressure_D4\round2');


%%
% T=readtable("Results.csv");
% clear all
figure
RH=8.05*10^16;
for i=3:6

T=readtable(fullfile(main_folder(i,1).name,"Results.csv"));

Volume=4/3*pi*( ( (T.Major+T.Minor)/4 )*0.33 ).^3*10^-18;
time=(0:100:(length(Volume)-1)*100)';

% Volume=4/3*pi*((T.Area/pi).^0.5).^3*0.33^3*10^-6;

f = fit(time(1:4), Volume(1:4), 'exp1');

    x_fit=min(time):1:max(time)*2;
    y_fit=f.a*exp(f.b*x_fit);

    % plot(x_fit,y_fit,'-');

    Q_init=abs(f.a*f.b);

    % d0=2.5; %µm
    % RH=8.05*10^16;

    P(i,:)={fullfile(main_folder(i,1).folder,main_folder(i,1).name) Volume(1) f.a f.b RH*Q_init RH};

    

plot(time,Volume*10^12,'o',LineWidth=3);
hold on
plot(x_fit,y_fit*10^12,'-',LineWidth=3);
% pause
end
%%
writetable("C:\Users\Anirban\Desktop",P);