function toggle_agy_smoke
    work = getenv('TOGGLE_AGY_WORK');
    input = readtable(fullfile(work, 'input.csv'));
    assert(isequal(input.value, [1; 2; 3]), 'Unexpected Python input');
    scaled = table(2 * input.value, 'VariableNames', {'value'});
    writetable(scaled, fullfile(work, 'scaled.csv'));
    fprintf('MATLAB R%s: wrote scaled.csv\n', version('-release'));
end
