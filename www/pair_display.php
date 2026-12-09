<?php

const PAIR_CLASSIFICATION_LEVELS = [
    'vsa' => 100,
    'sa' => 75.5,
    'ma' => 51,
    'a' => 44,
    'pa' => 35,
    'wa' => 26.5,
    'vwa' => 2,
    'na' => 0,
    'ia' => -7,
];

function pair_classification_data()
{
    static $data;
    return $data ??= json_decode(file_get_contents(__DIR__.'/../data/pairs.json'), true) ?? [];
}

function pair_classification_level($code)
{
    return PAIR_CLASSIFICATION_LEVELS[$code] ?? null;
}

function pair_classification_label($code)
{
    return pair_classification_data()['classification_codes'][$code] ?? $code ?? '-';
}

function compare_pair_classifications($a, $b)
{
    $left = pair_classification_level($a['classification'] ?? null);
    $right = pair_classification_level($b['classification'] ?? null);
    return ($right ?? -INF) <=> ($left ?? -INF);
}

function filter_pair_evidence($pair, $suspect)
{
    foreach (['references' => 'classification', 'antagonist_references' => 'antagonist'] as $references => $result)
    {
        if (empty($pair[$references])) continue;
        $pair[$references] = array_values(array_diff($pair[$references], $suspect));
        if (!$pair[$references]) unset($pair[$result]);
    }

    return isset($pair['classification']) || !empty($pair['antagonist']) ? $pair : null;
}

function catalog_classified_pairs()
{
    global $odors, $prots;
    static $by_odorant;
    if (isset($by_odorant)) return $by_odorant;

    $data = pair_classification_data();
    $suspect = $data['suspect_references'] ?? [];
    $by_odorant = [];
    foreach ($data['odorants'] ?? [] as $entry)
    {
        $oid = $entry['odorid'] ?? null;
        if (!isset($odors[$oid])) continue;

        $pairs = array_intersect_key($entry['receptors'], $prots);
        if ($suspect)
            foreach ($pairs as $receptor => $pair) $pairs[$receptor] = filter_pair_evidence($pair, $suspect);

        $by_odorant[$oid] = $pairs;
    }
    return $by_odorant;
}

function classified_pairs_for_receptor($receptor)
{
    global $odors, $prots;
    static $by_receptor = [];
    if (isset($by_receptor[$receptor])) return $by_receptor[$receptor];
    if (!isset($prots[$receptor])) return [];

    $catalog_pairs = catalog_classified_pairs();
    $pairs = [];
    foreach ($catalog_pairs as $oid => $receptors)
    {
        if (isset($receptors[$receptor])) $pairs[$oid] = $receptors[$receptor];
    }
    uasort($pairs, 'compare_pair_classifications');

    $top = $prots[$receptor]['best_agonist'] ?? null;
    // A null catalog entry marks a pair removed by the reference filter.
    if (isset($odors[$top]) && (isset($pairs[$top]) || !array_key_exists($receptor, $catalog_pairs[$top] ?? [])))
        $pairs = [$top => $pairs[$top] ?? []] + $pairs;
    return $by_receptor[$receptor] = $pairs;
}

function classified_pairs_for_odorant($oid)
{
    $pairs = array_filter(catalog_classified_pairs()[$oid] ?? []);
    uasort($pairs, 'compare_pair_classifications');
    return $pairs;
}

function pair_reference_links($ids, &$page_references)
{
    $references = pair_classification_data()['references'] ?? [];
    $links = [];
    foreach ($ids as $id)
    {
        if (!isset($references[$id])) continue;
        $url = $references[$id];
        $index = array_search($url, $page_references, true);
        if ($index === false)
        {
            $index = count($page_references);
            $page_references[] = $url;
        }
        $number = $index + 1;
        $links[$number] = "<a href=\"#\" onclick=\"openTab($('#tabRefs')[0], 'Refs'); return false;\">$number</a>";
    }
    return $links ? ' <sup>'.implode(', ', $links).'</sup>' : '';
}
