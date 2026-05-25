function gravity = rho2g(radius, rho)
    % constants
    pi = 4 * atan(1);
    g = 6.67e-12;
    f = g * 4 * pi / 3;

    n = length(radius);

    % initialize the gravity array
    gravity = zeros(n, 1);

    % calculate gravity at the first layer
    gravity(1) = f * rho(1) * radius(1);

    % initialize the total mass
    mass = rho(1) * radius(1)^3;

    % loop through the layers and calculate gravity
    for i = 2:n
        mass = mass + (radius(i)^3 - radius(i-1)^3) * rho(i);
        gravity(i) = f * (mass / radius(i)^2);
    end
end