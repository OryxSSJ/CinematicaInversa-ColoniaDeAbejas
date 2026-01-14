function ABC_robot()

clc; clear; close all;

%%PARÁMETROS

numeroFuentesNectar = 30;           
numeroAbejasObreras = numeroFuentesNectar;
numeroAbejasSupervisoras = numeroFuentesNectar;
limiteExploradora = 80;            
numeroIteraciones = 300;

% Límites de articulaciones
limitesArticulaciones = [ -pi,  pi;      % q1
                          -pi,  pi;      % q2
                           0 , 0.6;      % q3
                          -pi,  pi;      % q4
                          -pi,  pi ];    % q5

% Punto objetivo deseado
puntoObjetivo = [0.6, 0.1, 0.2];

%%INICIALIZACIÓN DE LA COLMENA

soluciones = zeros(numeroFuentesNectar,5);
distancias = zeros(numeroFuentesNectar,1);
contadorSinMejorar = zeros(numeroFuentesNectar,1);

% Inicializar todas las fuentes de néctar aleatoriamente
for i = 1:numeroFuentesNectar
    soluciones(i,:) = generarSolucionAleatoria(limitesArticulaciones);
    distancias(i) = funcionObjetivo(soluciones(i,:), puntoObjetivo);
end

[mejorDistanciaGlobal, idx] = min(distancias);
mejorSolucionGlobal = soluciones(idx,:);
historialMejorFitness = mejorDistanciaGlobal;

%%ABC

for iter = 1:numeroIteraciones

    %%FASE DE ABEJAS OBRERAS
    for i = 1:numeroAbejasObreras

        % Seleccionar otra solución distinta
        k = randi(numeroFuentesNectar);
        while k == i
            k = randi(numeroFuentesNectar);
        end

        nuevaSolucion = soluciones(i,:);
        indiceArt = randi(5);
        phi = (rand()*2 - 1);

        % Movimiento de exploración
        nuevaSolucion(indiceArt) = soluciones(i,indiceArt) + ...
                                   phi * (soluciones(i,indiceArt) - soluciones(k,indiceArt));

        % Aplicar límites
        nuevaSolucion = aplicarLimites(nuevaSolucion, limitesArticulaciones);

        nuevaDistancia = funcionObjetivo(nuevaSolucion, puntoObjetivo);

        %Reemplaza
        if nuevaDistancia < distancias(i)
            soluciones(i,:) = nuevaSolucion;
            distancias(i) = nuevaDistancia;
            contadorSinMejorar(i) = 0;
        else
            contadorSinMejorar(i) = contadorSinMejorar(i) + 1;
        end
    end

    %%FASE DE ABEJAS SUPERVISORAS
    aptitudes = 1 ./ (1 + distancias);
    probabilidades = aptitudes ./ sum(aptitudes);

    for s = 1:numeroAbejasSupervisoras

        fuenteSeleccionada = seleccionarFuente(probabilidades);

        k = randi(numeroFuentesNectar);
        while k == fuenteSeleccionada
            k = randi(numeroFuentesNectar);
        end

        nuevaSolucion = soluciones(fuenteSeleccionada,:);
        indiceArt = randi(5);
        phi = rand()*2 - 1;

        nuevaSolucion(indiceArt) = nuevaSolucion(indiceArt) + ...
                                   phi * (nuevaSolucion(indiceArt) - soluciones(k,indiceArt));

        nuevaSolucion = aplicarLimites(nuevaSolucion, limitesArticulaciones);
        nuevaDistancia = funcionObjetivo(nuevaSolucion, puntoObjetivo);

        if nuevaDistancia < distancias(fuenteSeleccionada)
            soluciones(fuenteSeleccionada,:) = nuevaSolucion;
            distancias(fuenteSeleccionada) = nuevaDistancia;
            contadorSinMejorar(fuenteSeleccionada) = 0;
        else
            contadorSinMejorar(fuenteSeleccionada) = contadorSinMejorar(fuenteSeleccionada) + 1;
        end
    end

    %%FASE DE ABEJAS EXPLORADORAS
    for i = 1:numeroFuentesNectar
        if contadorSinMejorar(i) > limiteExploradora
            soluciones(i,:) = generarSolucionAleatoria(limitesArticulaciones);
            distancias(i) = funcionObjetivo(soluciones(i,:), puntoObjetivo);
            contadorSinMejorar(i) = 0;
        end
    end

    %%ACTUALIZAR MEJOR SOLUCIÓN GLOBAL
    [minDist, idx] = min(distancias);
    if minDist < mejorDistanciaGlobal
        mejorDistanciaGlobal = minDist;
        mejorSolucionGlobal = soluciones(idx,:);
    end

    historialMejorFitness(end+1) = mejorDistanciaGlobal;

    % Mostrar avance
    if mod(iter,20) == 0
        fprintf("Iteración %d/%d | Mejor error = %.6f\n", ...
                 iter, numeroIteraciones, mejorDistanciaGlobal);
    end
end

%%RESULTADOS

fprintf("     RESULTADO FINAL DEL ALGORITMO ABC\n");
fprintf("Mejor solución (q1..q5):\n");
disp(mejorSolucionGlobal);
fprintf("Error final: %.6f m\n", mejorDistanciaGlobal);

posFinal = cinematicaDirecta(mejorSolucionGlobal);
fprintf("Posición alcanzada:  [%.3f  %.3f  %.3f]\n", posFinal);
fprintf("Posición objetivo:   [%.3f  %.3f  %.3f]\n", puntoObjetivo);

%%GRÁFICA DE FITNESS

figure;
plot(historialMejorFitness,'LineWidth',2);
grid on;
xlabel("Iteración");
ylabel("Error (distancia al punto objetivo)");
title("Convergencia del Algoritmo ABC");
set(gca,"FontSize",12);

%%GRÁFICA DEL ROBOT

graficarRobot(mejorSolucionGlobal, puntoObjetivo);

end

%%SUBFUNCIONES

function distancia = funcionObjetivo(q, puntoObjetivo)
    pos = cinematicaDirecta(q);
    distancia = norm(pos - puntoObjetivo);
end

function posicion = cinematicaDirecta(q)
    theta = [q(1), q(2), 0, q(4), q(5)];
    alpha = [-pi/2, pi/2, 0, -pi/2, pi/2];
    a = [0.5, 0.4, q(3), 0, 0.3];
    d = [0, 0, 0, 0, 0];

    T = eye(4);
    puntos = zeros(3,6);
    puntos(:,1) = [0;0;0];

    for i = 1:5
        T = T * dh(theta(i), alpha(i), a(i), d(i));
        puntos(:,i+1) = T(1:3,4);
    end

    posicion = puntos(:,end)';
end

function A = dh(theta, alpha, a, d)
    A = [cos(theta), -sin(theta)*cos(alpha),  sin(theta)*sin(alpha), a*cos(theta);
         sin(theta),  cos(theta)*cos(alpha), -cos(theta)*sin(alpha), a*sin(theta);
         0,           sin(alpha),             cos(alpha),            d;
         0,           0,                      0,                     1];
end

function solucion = generarSolucionAleatoria(limites)
    solucion = zeros(1,size(limites,1));
    for i = 1:size(limites,1)
        solucion(i) = limites(i,1) + rand()*(limites(i,2)-limites(i,1));
    end
end

function solucion = aplicarLimites(solucion, limites)
    for i = 1:length(solucion)
        solucion(i) = max(limites(i,1), min(solucion(i), limites(i,2)));
    end
end

function idx = seleccionarFuente(prob)
    r = rand();
    suma = 0;
    for i = 1:length(prob)
        suma = suma + prob(i);
        if r <= suma
            idx = i;
            return
        end
    end
    idx = length(prob);
end

function graficarRobot(q, puntoObjetivo)
    % Cinemática para graficar esqueleto
    theta = [q(1), q(2), 0, q(4), q(5)];
    alpha = [-pi/2, pi/2, 0, -pi/2, pi/2];
    a = [0.5, 0.4, q(3), 0, 0.3];
    d = [0,0,0,0,0];

    T = eye(4);
    puntos = zeros(3,6);
    puntos(:,1) = [0;0;0];

    for i = 1:5
        T = T * dh(theta(i), alpha(i), a(i), d(i));
        puntos(:,i+1) = T(1:3,4);
    end

    % Plot del robot
    figure;
    plot3(puntos(1,:), puntos(2,:), puntos(3,:), 'o-', 'LineWidth', 2);
    hold on;
    plot3(puntoObjetivo(1), puntoObjetivo(2), puntoObjetivo(3), 'r*', 'MarkerSize',12);
    grid on;
    xlabel("X");
    ylabel("Y");
    zlabel("Z");
    title("Representación 3D del Robot y Punto Objetivo");
    legend("Robot", "Punto Objetivo");
    axis equal;
end
