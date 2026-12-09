<?php
require_once(__DIR__.'/../www/pair_display.php');

global $odors, $refs;

$cwd = getcwd();
chdir(__DIR__);
chdir("..");
$odors = json_decode(file_get_contents("data/odorant.json"), true);
$refs = json_decode(file_get_contents("data/reference.json"), true);
chdir($cwd);

$synonyms =										// sienna is a cinnanom of synomyn
[
	"o-" => "ortho-",
	"m-" => "meta-",
	"p-" => "para-",
	"cis-" => "(Z)-",
	"trans-" => "(E)-",
];

foreach ($odors as $oid => $odor)
{
	$odors[$oid]["oid"] = $oid;
	if (!empty($odor["aroma"])) foreach ($odor["aroma"] as $url => $aroma)
	{
		if (!is_array($aroma)) die("Data error: ".print_r($odor, true));
		if (count($aroma) == 1 && false!==strpos($aroma[0], " ")) $odors[$oid]['aroma'][$url] = explode(" ", $aroma[0]);
	}
}

function trim_prefixes($what)
{
	return
		preg_replace("/[()]/", "",
		preg_replace(
		"/^(([0-9-]*[(][ERSZ0-9, +-]+[)]?[-,]?)|(([0-9A-Z,]+|[a-z])-)|((alpha|beta|gamma|delta|epsilon|zeta|eta|theta|iota|kappa|lambda|mu|nu|xi|omicron|pi|rho|sigma|tau|upsilon|phi|chi|psi|omega|o|ortho|m|meta|p|para|cis|trans)-))+/"
		, "", $what));
}

function odorcmp($a, $b)
{
	$A = strtolower(preg_replace("/[^a-zA-Z]/", '', trim_prefixes($a["full_name"])));
	$B = strtolower(preg_replace("/[^a-zA-Z]/", '', trim_prefixes($b["full_name"])));

	if ($A == $B)
	{
		$A = strtolower(preg_replace("/[^a-zA-Z0-9+-]/", '', trim_prefixes($a["full_name"])));
		$B = strtolower(preg_replace("/[^a-zA-Z0-9+-]/", '', trim_prefixes($b["full_name"])));		
	}
	if ($A == $B)
	{
		$A = $a["full_name"];
		$B = $b["full_name"];
	}

	if ($A == $B) return 0;
	else return ($A > $B) ? 1 : -1;
}

usort($odors, "odorcmp");

foreach ($odors as $k => $odor)
{
	$oid = $odor["oid"];
	$odors[$oid] = $odor;
	unset($odors[$k]);
}

$types =
[
	0 => "na",
	1 => "vwa",
	2 => "wa",
	3 => "ma",
	4 => "sa",
	5 => "vsa",
   -1 => "ia",
   -999 => "?",
];

$typenames =
[
	0 => "non-agonist",
	1 => "v. weak agonist",
	2 => "weak agonist",
	3 => "moderate agonist",
	4 => "strong agonist",
	5 => "v. strong agonist",
   -1 => "inverse agonist",
   -999 => "unknown",
];

$sepyt = array_flip($types);

function hellenicize($what)
{
	$what = preg_replace("/alpha([,-])/",   "&#x3B1;$1", $what);
    $what = preg_replace("/beta([,-])/",    "&#x3B2;$1", $what);
    $what = preg_replace("/gamma([,-])/",   "&#x3B3;$1", $what);
    $what = preg_replace("/delta([,-])/",   "&#x3B4;$1", $what);
    $what = preg_replace("/epsilon([,-])/", "&#x3B5;$1", $what);
    $what = preg_replace("/omega([,-])/",   "&#x3C9;$1", $what);
	return $what;
}

function empirical_pair($protein, $oid)
{
    return catalog_classified_pairs()[$oid][$protein] ?? null;
}

function best_empirical_pair($protein, $aroma, $as_object = false)
{
    global $sepyt;
    $odor = find_odorant($aroma);
    $pair = $odor ? (empirical_pair($protein, $odor['oid']) ?? []) : [];
    $code = $pair['classification'] ?? null;
    if (!$as_object) return $sepyt[$code] ?? ($code === 'a' ? $sepyt['ma'] : $sepyt['?']);
    if ($code !== null) $pair['type'] = $code;
    $reference = $pair['references'][0] ?? $pair['antagonist_references'][0] ?? null;
    $pair['ref'] = pair_classification_data()['references'][$reference] ?? null;
    return $pair;
}

function empirical_response($protein, $odorobj)
{
    $oid = $odorobj['oid'] ?? (find_odorant($odorobj['full_name'] ?? '')['oid'] ?? null);
    return $oid ? (empirical_pair($protein, $oid) ?? false) : false;
}

function is_agonist($response)
{
    $code = $response['classification'] ?? null;
    if ($code === 'ia') return -1;
    return (int)($code !== 'pa' && pair_classification_level($code) > 0);
}

function has_antagonists($protein)
{
    foreach (all_empirical_pairs_for_receptor($protein) as $pair)
        if (!empty($pair['antagonist'])) return true;
    return false;
}

function make_clickable_notes($notes)
{
	if ($notes[0] == "(insufficient data)") return $notes;
	$result = [];
	foreach ($notes as $key => $note) $result[$key] = "<a href=\"note.php?n=$note\">$note</a>";
	return $result;
}

function all_empirical_pairs_for_receptor($protein, $return_1dim = false, $agonists_only = false)
{
    global $odors, $prots;
    static $by_receptor = [];

    if (!isset($by_receptor[$protein]))
    {
        $pairs = [];
        foreach (array_keys($odors) as $oid)
        {
            $pair = empirical_pair($protein, $oid);
            if ($pair !== null) $pairs[$oid] = $pair;
        }
        uasort($pairs, 'compare_pair_classifications');

        $top = $prots[$protein]['best_agonist'] ?? null;
        if (isset($pairs[$top]) && is_agonist($pairs[$top]) > 0) $pairs = [$top => $pairs[$top]] + $pairs;
        $by_receptor[$protein] = $pairs;
    }

    $pairs = $by_receptor[$protein];
    if ($agonists_only) $pairs = array_filter($pairs, fn($pair) => is_agonist($pair) > 0);
    if ($return_1dim) return array_map(fn($pair) => pair_classification_level($pair['classification'] ?? null) ?? 0, $pairs);
    return $pairs;
}

function check_isomers($ligname, $randomize=true)
{
    $odor = find_odorant($ligname);
	if (!$odor) die("Odorant not found $ligname.\n");
	if (!isset($odor["isomers"])) return false;

	$result = [];
	foreach (array_keys($odor["isomers"]) as $iso) $result[] = "$iso-{$odor["full_name"]}";
	return $result;
}

function ensure_sdf_exists($ligname)
{
    if (!is_string($ligname) || strpos($ligname, "\0") !== false)
        throw new InvalidArgumentException("Invalid odorant name.");
    require_once(__DIR__."/../www/chem_process.php");
    $script = "import sys; import data.globals; import data.odorutils; "
        ."data.odorutils.load_odors(); data.odorutils.ensure_sdf_exists(sys.argv[1])";
    $result = chem_process_result([chem_python(), "-c", $script, $ligname], dirname(__DIR__), 120.0);
    if ($result["status"] !== 0)
        throw new RuntimeException("Odorant generation failed: ".trim($result["output"]));
}

function get_at_wt($element)
{
	static $elements = [];
	if (!count($elements))
	{
		$cwd = getcwd();
		chdir(__DIR__);
		chdir("..");
		$c = file_get_contents("data/elements.dat");
		$c = explode("\n", $c);
		for ($i=1; $i<256; $i++)
		{
			if (!isset($c[$i])) break;
			$ln = explode(" ", preg_replace("/\\s+/", " ", trim($c[$i])));

			$esym = $ln[1];
			$elements[$esym] = $ln;
		}
		chdir($cwd);
	}

	if (!isset($elements[$element])) return 0;
	return $elements[$element][4];
}

function get_mol_wt($odorant)
{
	$o = find_odorant($odorant);
	ensure_sdf_exists($o['full_name']);
	$sdfname = str_replace(" ", "_", "sdf/{$o['full_name']}.sdf");

	$cwd = getcwd();
	chdir(__DIR__);
	chdir("..");
	$c = file_get_contents($sdfname) or die("FAILED to open $sdfname for reading.");

	$retval = 0.0;
	$c = explode("\n", $c);
	$meta = explode(" ", preg_replace("/\\s+/", " ", trim($c[3])));
	$j = intval($meta[0]) + 4;
	for ($i=4; $i<$j; $i++)
	{
		$ln = explode(" ", preg_replace("/\\s+/", " ", trim($c[$i])));
		$atwt = get_at_wt($ln[3]);
		$retval += $atwt;
	}

	chdir($cwd);
	return $retval;
}

function find_odorant($aroma)
{
	$visited = [];
	return find_odorant_variant($aroma, $visited);
}

function find_odorant_variant($aroma, array &$visited)
{
	global $odors, $synonyms;
	if (!$aroma || isset($visited[$aroma])) return false;
	$visited[$aroma] = true;

	if (isset($odors[$aroma]))
	{
		$retval = $odors[$aroma];
		$retval['oid'] = $aroma;
		return $retval;
	}

	// Spaces and filename underscores mark chemical word boundaries.
	$normalize = function($name) {
		return preg_replace('/[^a-z0-9+_-]/', '', preg_replace('/[\s_]+/', '_', strtolower(trim($name))));
	};
	$aroma1 = $normalize($aroma);
	foreach ($odors as $oid => $o)
	{
		$namematch = false;
		for ($i=1; isset($o["name$i"]); $i++)
		{
			if ($normalize($o["name$i"]) == $aroma1) $namematch = true;
		}

		if ( $o['smiles'] == $aroma
			 || (isset($o['iupac']) && $normalize($o['iupac']) == $aroma1)
			 || $namematch
			 || $normalize($o['full_name']) == $aroma1
			)
		{
			$retval = $o;
			$retval['oid'] = $oid;
			return $retval;
		}
	}

	// Retain legacy compact-name lookup only when it identifies one compound.
	$compact = preg_replace('/[^a-z0-9+-]/', '', strtolower($aroma));
	$matches = [];
	foreach ($odors as $oid => $o)
	{
		if (preg_replace('/[^a-z0-9+-]/', '', strtolower($o['full_name'])) == $compact)
			$matches[$oid] = $o;
	}
	if (count($matches) > 1) return false;
	if (count($matches) == 1)
	{
		$oid = array_key_first($matches);
		$matches[$oid]['oid'] = $oid;
		return $matches[$oid];
	}

	foreach ($synonyms as $short => $long)
	{
		foreach ([$short => $long, $long => $short] as $prefix => $replacement)
		{
			// Match a prefix at the start of a name or after a non-letter.
			$pattern = '/(?<![A-Za-z])' . preg_quote($prefix, '/') . '/';
			$attempt = preg_replace($pattern, $replacement, $aroma);
			if ($attempt === $aroma) continue;
			$result = find_odorant_variant($attempt, $visited);
			if ($result) return $result;
		}
	}

	return false;
}
