<?php

function caller_shares_server_subnet(): bool
{
    $serverIp = $_SERVER['SERVER_ADDR'] ?? '';
    $callerIp = $_SERVER['REMOTE_ADDR'] ?? '';

    if (filter_var($serverIp, FILTER_VALIDATE_IP, FILTER_FLAG_IPV4) === false
        || filter_var($callerIp, FILTER_VALIDATE_IP, FILTER_FLAG_IPV4) === false)
    {
        return false;
    }

    $server = ip2long($serverIp);
    $caller = ip2long($callerIp);
    $interfaces = function_exists('net_get_interfaces') ? @net_get_interfaces() : [];
    $matched = false;
    foreach ($interfaces ?: [] as $interface)
    {
        foreach ($interface['unicast'] ?? [] as $address)
        {
            if (($address['address'] ?? '') !== $serverIp) continue;

            $mask = ip2long($address['netmask'] ?? '');
            if ($mask === false) continue;
            if (($server & $mask) !== ($caller & $mask)) return false;
            $matched = true;
        }
    }

    return $matched || ($server >> 16) === ($caller >> 16);
}
