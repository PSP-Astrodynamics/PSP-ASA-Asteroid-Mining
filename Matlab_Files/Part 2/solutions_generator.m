%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function Description: This function is the main orchestrator function
% that orchestrates the following functions:
%  + Generating candidate cycler orbits with a selected Earth position and
%       target position
%  + Calculating the deltaV required for an impulsive maneuver to go from
%       Earth's velocity around the Sun to being established in the Cycler
%       orbit
% 
%   INPUT VARIABLES:
%   NAME : Description. (unit) 
%   r2_vec : Cartesian Vector of the Target's position with respect to the Sun. (km)
%
%   OUTPUT VARIABLES:
%   NAME : Description. (unit) 
%   orbit_matrix : State Vector in Keplerian coordinates of all cycler orbits
%   deltaV: matrix of impulsive detlaV required for orbital insertion into
%           cycler orbit from Earth, corresponding to each row of
%           orbit_matrix
%   (a(km),e(dimensionless),i(rads),omega(rads),w(rads),v(rads),p(km))
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [deltaV] = solutions_generator(r2_vec)
%Original function outputs: [orbit_matrix,cost,delta_v_mag]

    %Generating an R1 vector using planetEphemeris function
    epoch = datetime('now'); % FUTURE IMPLEMENTATION: User inputs start date
    [r1_vec,v1_vec] = planetEphemeris(juliandate(epoch), 'Sun', 'Earth', '432t');
    earthState = [r1_vec,v1_vec]';
    r1_vec = r1_vec(:);

    disp(earthState)

    [char_star] = load_characteristic_values();

    orbit_matrix = lambert_solver(r1_vec,r2_vec);

    %orbit visualization function goes here
    % orbitVisualization(orbitMatrix); 

    %magnitudes of position vectors

    r1 = norm(r1_vec);
    r2 = norm(r2_vec);

    load_characteristic_values();
    %VE = 29.78./char_star.v; 

    %calculate delta V for each solution of the orbit matrix
    [deltaV] = deltaV_ver2(earthState,orbit_matrix);


    % 
    % orbital_period = sqrt((orbit_matrix(:,1).^3)./((char_star.mu)./(4*pi^2)));
    % 
    % delta_v_mag = sqrt(sum(delta_v.^2,2));
    % 
    % cost = orbital_period .* delta_v_mag;

end