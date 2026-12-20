# CLAUDE.md — meditrack (mobile)

React Native (Expo SDK 51), TypeScript. iOS + Android from one codebase.

## Commands
- `npm ci && npx expo start`
- `npm test` — jest with `@testing-library/react-native`.
- `npm run typecheck` — tsc --noEmit.
- E2E (Detox) runs only in CI against the release build.

## Structure
- `src/screens/` — one folder per screen, its components beside it.
- `src/store/` — zustand stores; screens never touch the API layer
  directly, they call hooks in `src/api/hooks/`.

## Rules
- Navigation params are typed in `src/navigation/types.ts`; adding a route
  without a type fails the build.
- Platform-specific code lives in `.ios.ts` / `.android.ts` file suffixes,
  not in runtime `Platform.OS` branches, unless the difference is one line.
- Health data: never log a patient identifier; the redaction test in
  `src/store/__tests__/redaction.test.ts` guards this.
