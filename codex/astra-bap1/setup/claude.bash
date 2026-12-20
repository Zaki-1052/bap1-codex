# setup/claude.bash
# Run Claude Code with the EC2 operator's dedicated subscription token.
token_file="$HOME/astra-claude-token"
if [[ ${1-} == save-token ]]; then
    umask 077
    set -o noclobber
    IFS= read -rs -p "Paste only the token from claude setup-token, then press Enter: " token || exit 1
    printf '\n'
    if [[ -z $token || $token == *[[:space:]]* ]]; then
        echo "Expected a single nonempty token without whitespace." >&2
        exit 1
    fi
    printf '%s\n' "$token" > "$token_file" || exit 1
    echo "Saved $token_file"
    exit 0
fi

IFS= read -r CLAUDE_CODE_OAUTH_TOKEN < "$token_file" || exit 1
: "${CLAUDE_CODE_OAUTH_TOKEN:?Empty Claude token}"
unset ANTHROPIC_API_KEY ANTHROPIC_AUTH_TOKEN
export CLAUDE_CODE_OAUTH_TOKEN
exec claude "$@"
