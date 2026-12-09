<?php
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");
require_once("receptor_notes.php");

$mixttl = preg_replace("/[^A-Za-z0-9 +_-]/", "", @$_REQUEST['mixttl']) ?: "Mixture";

$mixture = [];
foreach ($_REQUEST as $key => $value)
{
    if (floatval($value))
    {
        $o = find_odorant($key);
        if ($o) $mixture[$o['oid']] = floatval($value);
    }
}

if (@$_REQUEST['add'])
{
    $o = find_odorant($_REQUEST['add']);
    if ($o) $mixture[$o['oid']] = floatval(@$_REQUEST['addwt'] ?: 1);
}

$correlations = receptor_note_correlations();


$page_title = $mixttl;

include("header.php");

// echo get_mol_wt("civetone");

?>
<form action="" method="GET">
<br>Mixture name:
<input type="text" name="mixttl" value="<?php echo $mixttl; ?>">
<table class="rcplist">
<tr>
    <th>Compound</th>
    <th>Rel. Amt. w/w</th>
    <th>Mol. wt.</th>
    <th>% molar</th>
<?php
$mixtbl = [];
$ttlmol = 0.0;
foreach ($mixture as $oid => $amtww)
{
    $odor = $odors[$oid];
    $r = [$odor['full_name']];

    $r[] = "<input size=\"4\" type=\"text\" name=\"$oid\" value=\"$amtww\" style=\"text-align: right;\"><br>\n";

    $r[] = $mw = get_mol_wt($odor['full_name']);
    $ttlmol += $r[] = $mw * $amtww;

    $mixtbl[$oid] = $r;
}

$moldiv = $ttlmol ? (100.0 / $ttlmol) : 1;
foreach ($mixtbl as $k => $r) $mixtbl[$k][3] = round( $r[3] * $moldiv, 5 );

foreach ($mixtbl as $r) echo "<tr><td>".implode("</td><td>", $r)."</td></tr>\n";
?>
<tr>
    <td>Add: <select name="add">
        <option value="">-----</option>
        <?php foreach ($odors as $oid => $o) echo "<option value=\"{$oid}\">{$o['full_name']}</option>\n"; ?>
        </select>
    </td>
    <td colspan="2">
        <input size="4" type="text" name="addwt" value="" style="text-align: right;">
    </td>
    <td>
        <input type="submit" value="Update">
    </td>
</table>
</form>

<div class="scrollh">
<?php
$responses = [];
foreach (array_keys($mixtbl) as $oid)
{
    $name = htmlspecialchars($odors[$oid]['full_name']);
    foreach (classified_pairs_for_odorant($oid) as $rcpid => $pair)
    {
        $code = $pair['classification'] ?? null;
        $direction = is_agonist($pair);
        if ($direction > 0 || $code === 'pa')
        {
            $label = htmlspecialchars(pair_classification_label($code));
            $responses[$rcpid]['agonists'][] = "$name (<abbr title=\"$label\">$code</abbr>)";
        }
        if ($direction < 0)
            $responses[$rcpid]['inhibitory'][] = "$name (<abbr title=\"inverse agonist\">ia</abbr>)";
        if (!empty($pair['antagonist']))
            $responses[$rcpid]['inhibitory'][] = "$name (antagonist)";
    }
}
ksort($responses, SORT_NATURAL);

?>

<table class="rcplist">
<tr>
    <th>Receptor</th>
    <th>Agonist and probable agonist ingredients</th>
    <th>Inverse agonist and antagonist ingredients</th>
    <th>Correlated Notes</th>
</tr>
<?php
foreach ($responses as $rcpid => $response)
{
    $agonists = implode(', ', $response['agonists'] ?? []) ?: '-';
    $inhibitory = implode(', ', $response['inhibitory'] ?? []) ?: '-';
    $notes = htmlspecialchars(substr(get_notes_for_receptor($rcpid, $correlations), 0, 123));
    echo "<tr><td><a href=\"receptor.php?r=$rcpid\" target=\"_rcp\">$rcpid</a></td>"
        ."<td>$agonists</td><td>$inhibitory</td><td>$notes</td></tr>\n";
}
?>
</table>
</div>
