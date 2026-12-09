<?php

function fixfail_model_path(string $protid, string $odor_name): string
{
    $family = family_from_protid($protid);
    $name = str_replace(' ', '_', $odor_name);
    return "out/$family/$protid/$protid~$name.active.model1.pdb";
}

function running_fixfail_models(array $prots, array $processes): array
{
    $root = dirname(__DIR__);
    $running = [];
    foreach ($processes as $process)
    {
        if ($process['program'] !== 'hm/fixfail.py' || count($process['args']) < 2) continue;
        [$protid, $model] = $process['args'];
        if ($model === '') continue;

        $protid = strtoupper($protid);
        if (substr($protid, -1) === 'A') $protid = substr($protid, 0, -1);
        if (!isset($prots[$protid])) continue;

        if (strpos($model, "$root/") === 0) $model = substr($model, strlen($root) + 1);
        if (strpos($model, './') === 0) $model = substr($model, 2);
        if (strpos($model, 'out/') !== 0)
        {
            if (strpbrk($model, '/\\') !== false) continue;
            $odor = find_odorant($model);
            if (!$odor) continue;
            $model = fixfail_model_path($protid, $odor['full_name']);
        }

        $running[$protid][$model] = true;
    }
    return $running;
}
