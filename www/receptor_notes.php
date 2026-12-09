<?php 
$cwd = getcwd();
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");
chdir($cwd);

global $prots, $odors;

function correlate_receptors_aromanotes()
{
	global $prots, $odors;

    $xvals = [];            // Per-receptor response scores by odorant.

    foreach (array_keys($prots) as $rcpid)
    {
        $ep = all_empirical_pairs_for_receptor($rcpid, true);
        if (count($ep) < 2) continue;

        $xvals[$rcpid] = [];
        foreach ($odors as $oid => $odor)
        {
            $adjustment = in_array($odor['full_name'], ['indole', 'skatole'], true) ? 0.333 : 1;
            $xval = $adjustment * ($ep[$oid] ?? 0);
            $xvals[$rcpid][$oid] = $xval;

            $btree = $prots[$rcpid]['btree'] ?? '';
            while (strlen($btree) > 5)
            {
                $btree = substr($btree, 0, -1);
                if (isset($xvals[$btree][$oid])) $xvals[$btree][$oid] += $xval;
                else $xvals[$btree][$oid] = $xval;
            }
        }
    }

    $note_odorants = [];
    $note_counts = [];
    foreach ($odors as $oid => $odor)
    {
        if (!isset($odor['aroma']) || !is_array($odor['aroma'])) continue;
        $multiple_sources = count($odor['aroma']) > 1;
        foreach ($odor['aroma'] as $refurl => $pqlist)
        {
            if (!is_array($pqlist)) die("Problem with odorant ".print_r($odor, true));
            foreach (array_unique($pqlist) as $pq)
            {
                $note_odorants[$pq] ??= [];
                if ($multiple_sources && $refurl === "http://www.primaryodors.org") continue;
                $note_odorants[$pq][$oid] = true;
                $note_counts[$pq] = ($note_counts[$pq] ?? 0) + 1;
            }
        }
    }

    $sample_count = count($odors);
    $note_variances = [];
    foreach ($note_odorants as $pq => $matches)
    {
        $presence_count = count($matches);
        if (($note_counts[$pq] ?? 0) < 3 || $presence_count === $sample_count) continue;
        $note_variances[$pq] = $presence_count * (1 - $presence_count / $sample_count);
    }

    $correlations = [];

    foreach ($xvals as $rcpid => $xv)
    {
        $mean = array_sum($xv) / $sample_count;
        $response_variance = 0.0;
        foreach ($xv as $response) $response_variance += ($response - $mean) ** 2;
        if ($response_variance == 0) continue;

        foreach ($note_variances as $pq => $note_variance)
        {
            // Pearson covariance for a binary note uses only the odorants where the note is present.
            $covariance = 0.0;
            foreach ($note_odorants[$pq] as $oid => $_) $covariance += $xv[$oid] - $mean;
            if ($covariance > 0) $correlations[$rcpid][$pq] = $covariance / sqrt($response_variance * $note_variance);
        }
    }

    foreach ($correlations as $btree => $pqcorrs)
    {
        if (isset($prots[$btree])) continue;
        $lbt = strlen($btree);
        foreach ($prots as $rcpid => $prot)
        {
            if (substr($prot['btree'] ?? '', 0, $lbt) != $btree) continue;
            foreach ($pqcorrs as $pq => $corr)
            {
                if (@$correlations[$rcpid][$pq]) $correlations[$rcpid][$pq] += 0.2*$corr;
            }
        }
    }

    foreach (array_keys($prots) as $rcpid)
    {
        if (@$correlations[$rcpid]) arsort($correlations[$rcpid]);
    }

    return $correlations;
}

function receptor_note_correlations()
{
    $root = dirname(__DIR__);
    $cache = "$root/data/receptor_pq.json";
    $inputs = [__FILE__, "$root/www/pair_display.php", "$root/data/odorutils.php",
               "$root/data/pairs.json", "$root/data/odorant.json", "$root/data/receptor.json",
               "$root/data/reference.json"];
    $fingerprint = fn() => implode('', array_map(fn($file) => hash_file('sha256', $file), $inputs));
    $signature = $fingerprint();
    $stored = is_readable($cache) ? json_decode(file_get_contents($cache), true) : null;
    if (($stored['signature'] ?? null) === $signature && is_array($stored['correlations'] ?? null)) return $stored['correlations'];

    $correlations = correlate_receptors_aromanotes();
    if (is_writable(dirname($cache)) && $signature === $fingerprint())
    {
        $temporary = @tempnam(dirname($cache), '.aroma-notes-');
        if ($temporary !== false)
        {
            $body = json_encode(['signature' => $signature, 'correlations' => $correlations]);
            $mode = 0600 | (fileperms("$root/data/pairs.json") & 0044);
            if ($body !== false && file_put_contents($temporary, $body) === strlen($body) && chmod($temporary, $mode))
                @rename($temporary, $cache);
            if (is_file($temporary)) unlink($temporary);
        }
    }
    return $correlations;
}

function get_notes_for_receptor($rcpid, $correlations)
{
    if (!isset($correlations[$rcpid])) return "(insufficient data)";

    $maxcorr = floatval(max($correlations[$rcpid]));
    $threshold = $maxcorr / 2;
    $retval = [];
    foreach ($correlations[$rcpid] as $pq => $corr)
    {
        if ($corr >= $threshold) $retval[] = $pq;
    }

    $retval = implode(", ", $retval);
    return $retval;
}
