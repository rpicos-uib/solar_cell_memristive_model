function [V,I, Vmax, Fmax]=dibuja_datos_AR(freq, Vmax, tipus)

dibuxa=0; %if =1, it plots lots of things....

Vmax
%close all;

directory='datos_29_7_2022';
%ficheros=dir("*V*1H*SEN*.csv");

filefilter=strcat(directory,'/','*',Vmax,'Vpp-',freq,'H*',tipus,'*.csv')
%filefilter=strcat(directory,'/','*',num2str(Vmax),'Vpp-',num2str(freq),'H*SEN*.csv');

%ficheros=dir(strcat(directory,'/','*',num2str(Vmax),'V*',num2str(freq),'H*TRI*.csv'));
ficheros=dir(filefilter)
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

if(dibuxa>1)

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
