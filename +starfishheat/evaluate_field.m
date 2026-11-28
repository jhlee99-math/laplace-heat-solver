function values = evaluate_field(fieldHandleOrValues, points)
%EVALUATE_FIELD  Evaluate a function handle f(x, y) at 2 x M points, or validate a value vector.

numPoints = size(points, 2);

if isa(fieldHandleOrValues, 'function_handle')
    values = fieldHandleOrValues(points(1,:), points(2,:));
elseif isnumeric(fieldHandleOrValues)
    values = fieldHandleOrValues(:);
    if numel(values) ~= numPoints
        error('Field values must match the number of evaluation points.');
    end
else
    error('Field input must be a function handle or a numeric vector.');
end

values = values(:);
end
