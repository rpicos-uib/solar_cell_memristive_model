% USES data from datos_29_7_2022
%function modelo_memdiodo()
close all

% A trick to plot everything in linear or log:
kind_plot=1; % 1=log scale

freq=100;

[V,I, Vpp, frec]=dibuja_datos_AR(freq);

% We remove the current at V=zero!!
Imin=mean(I(V==0))
I=I-Imin;

% Let's make automatic figures:
figura=1;
dx=500;
dy=dx*3/4;
position=[100-dx 100 dx dy];

position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

if(kind_plot==1)
    semilogy(V,fplot(I,kind_plot),'b','DisplayName','Data');
else
    plot(V,fplot(I,kind_plot),'b','DisplayName','Data');
end
hold on
legend('Location','northwest')
grid on
%plot the axis:

if(kind_plot~=1)
    plot(xlim,[0 0],'k', 'HandleVisibility','off');
    plot([0 0], ylim,'k', 'HandleVisibility','off');
end
xlabel('V (V)')
ylabel('I (A)')
%set(gcf,'Position',[2000 300 1200 900])
set(gcf,'Position',[2800 50 600 450])



% Now, the model:
% based on I=I0*(exp(v/nkt) - 1 );


% FIT THE POSITIVE DIODE:
%Im = I0.*(exp(V/nkt) - 1);
index=find(I>=0);
xdata=V(index);
ydata=I(index);
% https://es.mathworks.com/help/optim/ug/nonlinear-data-fitting-example.html
%Vm = nkt.*log(1+I/I0) + I*R;
F1=@(x,xdata)(x(1)*0.0256*log(1+xdata/(x(2)*1e-8))+xdata*x(3));
x0=[11 1e-3 1000 ]; % nVt, I0, Rp
%opts = optimoptions(,'StepTolerance',1e-12);
[x,resnorm,~,exitflag,output] = lsqcurvefit(F1,x0,ydata,xdata)

Vm=F1(x,ydata);
plot(Vm,fplot(ydata,kind_plot),'r-o','DisplayName','Model');
xpos=x;

fprintf("Result of initial fitting: I0=%e\t, n=%f\t, R=%f\n",x(2)*1e-8,x(1),x(3));

% FIT THE NEGATIVE DIODE:
%Im = I0.*(exp(V/nkt) - 1);
index=find(I<=0);
xdata=-V(index);
ydata=-I(index);
% https://es.mathworks.com/help/optim/ug/nonlinear-data-fitting-example.html
%Vm = nkt.*log(1+I/I0) + I*R;
F2=@(x,xdata)(0*x(1)*0.0256*log(1+xdata/(x(2)*1e-8))+xdata*x(3));
x0=[10 1e-3 1000 ]; % nVt, I0, Rp
%opts = optimoptions(,'StepTolerance',1e-12);
[x,resnorm,~,exitflag,output] = lsqcurvefit(F2,x0,ydata,xdata)

Vm=F2(x,ydata);
plot(-Vm,fplot(-ydata,kind_plot),'g-x','DisplayName','Model');

fprintf("Result of initial fitting: I0=%e\t, n=%f\t, R=%f\n",x(2)*1e-8,x(1),x(3));
xneg=x;

%%%%%%%%%%%%%%%%%%%%5
% OK. Now we already have a nice "static" fit to the experimental data:
% a diode in the positive part, and a high resistance in the negative one.
% Now, let's include some memristive behaviour into the resistors:
% Let's keep the previous data and use a modification into them:
% R = R*(1 + alpha*Q);
% Qc is the charge at the contact
% Qd is the charge at the device
%

Qc=I*0;
Qd=Qc;
ll=length(Qc);
Q0=0;
Qc(1)=Q0;
Qd(1)=Q0;


%dt=0.01;

% Parameters for the contact:
a_trapc=0.01;
tauc=0.2;
% Parameters for the device
a_trapd=0.05;
taud=0.01;


dt=0.01/freq;
% Parameters for the contact:
a_trapc=0.01;
tauc=0.2;
% Parameters for the device
a_trapd=0.05;
taud=0.01;



Qmaxx=1e-6;
Qmaxx2=1e-9;

for i=2:ll
%    Q(i)=Q(i-1) + dt*( I(i-1)*a_trap - Q(i-1)/tau);
    Qcfactor=1/(1 +   exp(( abs(Qc(i-1)) - Qmaxx )/Qmaxx2 ) );
    Qc(i)=Qc(i-1) + dt*( (I(i-1))*a_trapc*Qcfactor - Qc(i-1)/tauc);
    Qc(i)=max(Qc(i),-Qmaxx);
    Qc(i)=min(Qc(i),Qmaxx);
    Qdfactor=1/(1 +   exp( Qd(i-1)/Qmaxx )  );
    Qd(i)=Qd(i-1) + dt*( (I(i-1))*a_trapd*Qdfactor - Qd(i-1)/taud);
    Qd(i)=max(Qd(i),-Qmaxx);
    Qd(i)=min(Qd(i),Qmaxx);
end

np=xpos(1);
I0pos=xpos(2)*1e-8;
Rpos=xpos(3);
Rneg=xneg(3);

% Unified function:
F0=@(x,xdata) ( np*0.0256*log(1+max(0,xdata)/(I0pos))+xdata*Rpos + min(xdata,0)*Rneg);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

Is=smooth(I,10);
Videal=F0(0,Is);
if(kind_plot==1)
%    semilogy(Videal,fplot(I,kind_plot),'r-','DisplayName','Ideal Diode');
    hold on
    semilogy(V,(fplot(I,kind_plot)),'b','DisplayName','data');
    ylabel("I (A)")
    xlabel("V (V)")
else
%    plot(Videal,I,'r-','DisplayName','Ideal Diode');
    hold on
    plot(V,(fplot(I,kind_plot)),'b','DisplayName','data');
    ylabel("I (A)")
    xlabel("V (V)")
end
grid on

% This is assuming only the R are depending on Qc
Fq=@(x,xdata) ( np*0.0256*log(1+max(0,xdata)/(I0pos))+xdata.*x(3).*(1+x(1)*Qc) + min(xdata,0).*x(4).*(1+x(2)*Qc));

% This is assuming that the R and I0 are depending on sqrt(Qc)
Fq2=@(x,xdata) ( np.*x(5).*(1+x(6).*power(max(0,xdata),0.25) ).*0.0256.*log(1+max(0,xdata)./(I0pos )) + xdata.*x(3).*(1+x(1)*Qc) + min(xdata,0).*x(4).*(1+x(2)*Qc));
%Fq2=@(x,xdata) ( np2*0.0256*log(1+max(0,xdata)./(I0pos.*x(5).*(1+x(6).*max(0,log(max(0,Qd))) )))+xdata.*x(3).*(1+x(1)*Qc) + min(xdata,0).*x(4).*(1+x(2)*Qc));
%*1.*(1+0*x(6).*power(max(0,Qd),0.3).

% Parameters for Fq
apos=2e4;
aR=1;
aneg=1.5e6;
aN=1.5;
np=1.0;

% Parameters for Fq2
apos2=2e3;
aR2=2.2;
aneg2=1.5e6;
aN2=1.5;
nI02=1.8;
aI02=-4;
np2=1;


Vmod=Fq([apos aneg aR*Rpos aN*Rneg],Is);
if(kind_plot==1)
    semilogy(Vmod,fplot(I,kind_plot),'g','DisplayName','Memdiode');
else
    plot(Vmod,fplot(I,kind_plot),'g','DisplayName','Memdiode');
    plot_axis();
end
%set(gcf,'Position',[2800 600 600 450])
%set(gcf,'Position',[2000 600 1200 900])
legend

Vmod2=Fq2([apos2 aneg2 aR2*Rpos aN2*Rneg nI02 aI02],Is);
%plot(Vmod2,fplot(I,kind_plot),'cyan','DisplayName','Memdiode 2');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

nequiv=np.*nI02.*(1+aI02.*power(max(0,I),0.5) );
plot(V,nequiv);
title('n equivalent')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

plot(V-Vmod,'b','DisplayName','Model')
hold on
plot(V-Videal,'r','DisplayName','Ideal')
plot_axis();

plot(V/6,'g-.','DisplayName','Voltage')

plot(0.7*Qc/max(Qc),'g--','DisplayName','Charge C')
plot(0.7*Qd/max(Qd),'cyan--','DisplayName','Charge D')
legend
%set(gcf,'Position',[2200 600 600 450])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Seguir desde aqui
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parece que podemos relacionar el exceso de V con la carga que estamos
% acumulando, cosa que tiene sentido...
%



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

plot(Qc)
set(gcf,'Position',[2200 0 600 450])


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;

semilogy(Vmod,abs(I),'g');
hold on
semilogy(V,smooth(abs(I),10),'b');
semilogy(Vmod2,abs(I),'cyan');



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;
Qexp=cumtrapz(I);
Fexp=cumtrapz(V);
Fmod=cumtrapz(Vmod);

plot(Fexp,Qexp,'b');
hold on
plot(Fmod,Qexp,'g');
plot_axis();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;
plot(Fexp,'b');
hold on
plot(Fmod,'g');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
position=position+[dx 0 0 0];
h=figure(figura);
h.Position=position;
figura=figura+1;
plot(V,'b');
hold on
plot(Vmod,'g');



function plot_axis()
%plot the axis:
plot(xlim,[0 0],'k', 'HandleVisibility','off');
plot([0 0], ylim,'k', 'HandleVisibility','off');
xlabel('V (V)')
ylabel('I (A)');
end


function [V,I, Vmax, Fmax]=dibuja_datos_AR(freq)

dibuxa=0; %if =1, it plots lots of things....

%close all;

directory='datos_29_7_2022';
%ficheros=dir("*V*1H*SEN*.csv");
ficheros=dir(strcat(directory,'/','*4V*',num2str(freq),'H*TRI*.csv'));
%ficheros=dir("*V*Hz*.csv");

ll=length(ficheros);

for i=1:ll
%for i=[8, 9, 10, 11, 12]
    filenom=strcat(directory,'/',ficheros(i).name)
    M=csvread(filenom);
    
    freq=textscan(filenom(12:16),'%f');
    frec=freq{1}; % Contiene la frecuencia de la señal
    C=textscan(filenom,"(%f,%f)-%fVpp-%fHz");
    Vpp=C{3};
    frec=C{4};
    filelabel=[num2str(Vpp) 'Vpp@' num2str(frec) 'Hz'];
    
    V=M(1:2:end);
    I=M(2:2:end);
    Vmax=num2str(Vpp);
    Fmax=num2str(frec);
    
% Falta sacar cuantos puntos hay entre máximo, dividir por el período, y
% a partir de ahí determinar el dt para integrar Q y F:
    
    lj=length(V);
    xmax=1;
    xmin=1;
    for j=3:(lj-1)
        if (V(j-2)<V(j)) & (V(j)>V(j+2))  
            xmax=j;
            break
        end
        
    end
    for j=xmax:(lj-1)
        if (V(j-2)>V(j)) & (V(j)<V(j+2))  
            xmin=j;
            break
        end
        
    end
    
    % The period is twice the number of points between max and min
    Tj=2*(xmin-xmax);
    % The time interval is the numb'HandleVisibility','off'er of points divided by the freq
    dt=1/(Tj*frec);
    dt=1;
    F=dt*cumtrapz((V))/max(V);
    Q=dt*cumtrapz(I)/max(I);

    if(dibuxa>0)
    
    figure(1)
    plot(V,I,'DisplayName',filelabel)
    hold on

    figure(3)
    plot(V,log10(abs(I)),'DisplayName',filelabel)
    hold on
    
    %     
    figure(2)
    paso=ceil(length(F)/200);
    plot(F(1:paso:end)/max(F),Q(1:paso:end)/max(Q),'x','DisplayName',filelabel)
    hold on

    end

end

if(dibuxa>0)

figure(1)
legend('Location','northwest')
grid on
plot_axis();

set(gcf,'Position',[100 100 400 300])


figure(2)
legend('Location','northwest')
grid on
%plot the axis:
plot(xlim,[0 0],'k', 'HandleVisibility','off');
plot([0 0], ylim,'k', 'HandleVisibility','off');
xlabel('F (V·s)')
ylabel('Q (C)')
set(gcf,'Position',[700 100 400 300])

figure(3)
legend('Location','northwest')
grid on
xlabel('V (V)')
ylabel('I (A)')
set(gcf,'Position',[1400 100 400 300])
end

end

function Y=fplot(X, kind)
    if(kind==1)
    % If we wish to plot in log scale:
        Y=abs(X);
    else
    % If we wish to plot in linear scale:
        Y=X;
    end
    Y=smooth(Y,10);
end

%end